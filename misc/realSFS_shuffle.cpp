//realSFS shuffle: put the sites of one or more populations in -nblocks blocks at random, with the
//rule of window EM (-em window): site number g (counted over the sites that are used, in the order
//they are read) goes in block site_block(seed,g,nblocks). So with the same -seed the blocks hold the
//same sites as the blocks window EM makes in memory.
//The sites are read in pieces, so the memory is bounded by -maxmem.
//Every block of every population is a saf file (safv4) with the sites in the order they are read, so
//with their chromosomes and positions: an ordinary sorted saf file with a part of the sites. The
//blocks are written by -P threads, thread t writes the blocks b with b%P==t. Each file has a
//buffer: the data is put in bgzf blocks with bgzf_compress, and they are appended to the file when
//the buffer is full, so only one file is open at a time. Every chromosome starts in a new bgzf block
//(as angsd writes saf files) and the bgzf EOF block is written last, so a file of a run that stopped
//has no EOF block. The lists of the blocks of each population are written last.
#include <cerrno>
#include <climits>
#include <cmath>
#include <vector>
#include <pthread.h>
#include <sys/stat.h>
#include <sys/statvfs.h>
#include "realSFS_args.h"
#include "realSFS_shared.h"
#include "realSFS_shuffle.h"
#include "realSFS_optim.h"
extern int howOften;
#include "multisafreader.hpp"
#include "Matrix.hpp"

static void shuffle_usage()
{
  fprintf(stderr,"\t-> realSFS shuffle pop1.saf.idx [pop2.saf.idx [pop3.saf.idx]] -outname X [options]\n");
  fprintf(stderr,"\t-> Puts the sites in -nblocks blocks at random, as window EM (-em window) does, with the same\n");
  fprintf(stderr,"\t-> -seed the blocks hold the same sites. Only the sites in all populations are used\n");
  fprintf(stderr,"\t-> Every block of every population is a saf file with the sites in their order, with their\n");
  fprintf(stderr,"\t-> chromosomes and positions: X.pop0.block000.saf.idx etc., listed in X.pop0.list etc.\n");
  fprintf(stderr,"\t-> Window EM reads them one block at a time: realSFS X.pop0.list X.pop1.list -em window\n");
  fprintf(stderr,"\t-> Options:\n");
  fprintf(stderr,"\t   -outname X\tthe output (required), directories in it that don't exist are made\n");
  fprintf(stderr,"\t   -nblocks 500\tnumber of blocks (1 to 65535)\n");
  fprintf(stderr,"\t   -seed 0\tseed of the blocks, 0 uses the time (and prints the seed)\n");
  fprintf(stderr,"\t   -maxmem 8\tabout the most memory in GB\n");
  fprintf(stderr,"\t   -P 4\t\tthreads\n");
  fprintf(stderr,"\t   -r chr[:start-stop]\tonly this region\n");
  fprintf(stderr,"\t   -sites FILE\tonly these sites\n");
}

//the directories in the path of outname that don't exist are made, as mkdir -p
static void make_dirs(const char *outname)
{
  char *path = strdup(outname);
  for(char *p=path+1; *p; p++){
    if(*p!='/')
      continue;
    *p = '\0';
    if(mkdir(path,0777)!=0&&errno!=EEXIST){
      fprintf(stderr,"\t-> Problem making the directory \'%s\' of -outname: %s\n",path,strerror(errno));
      exit(1);
    }
    struct stat st;
    if(stat(path,&st)!=0||!S_ISDIR(st.st_mode)){
      fprintf(stderr,"\t-> \'%s\' of -outname is not a directory\n",path);
      exit(1);
    }
    *p = '/';
  }
  free(path);
}

//the size of the .saf.gz and .saf.pos.gz of the .saf.idx file fname
static size_t data_size(const char *fname)
{
  size_t len = strlen(fname);
  char *tmp = (char*)calloc(len+10,1);
  memcpy(tmp,fname,len-3);//without idx
  strcat(tmp,"gz");
  size_t ret = fsize(tmp);
  memcpy(tmp+len-3,"pos.gz",7);
  ret += fsize(tmp);
  free(tmp);
  return ret;
}

//warn if the output (about as large as the input that is used) may not fit on the disk
static void check_disk(std::vector<persaf *> &saf,args *arg)
{
  double out = 0;
  for(size_t i=0;i<saf.size();i++){
    size_t in = 0;
    for(size_t f=0;f<saf[i]->fnames.size();f++)
      in += data_size(saf[i]->fnames[f]);
    double frac = 1;
    if(arg->chooseChr&&saf[i]->nSites>0)
      frac = (double)helper(saf[i],arg->chooseChr)/saf[i]->nSites;
    out += in*frac;
  }
  char *dir = strdup(arg->outname);
  char *slash = strrchr(dir,'/');
  if(slash==NULL){
    free(dir);
    dir = strdup(".");
  }else if(slash==dir)
    slash[1] = '\0';
  else
    slash[0] = '\0';
  struct statvfs vfs;
  if(statvfs(dir,&vfs)==0){
    double avail = (double)vfs.f_bavail*vfs.f_frsize;
    if(avail<out)
      fprintf(stderr,"\t-> Warning: the output will be about %.1f GB, but only %.1f GB is free in \'%s\'\n",out/1e9,avail/1e9,dir);
  }
  free(dir);
}

//a .saf.gz or .saf.pos.gz of a block
struct bgzf_buf{
  char *fname;
  unsigned char *raw;//the data of the next bgzf block
  size_t rawLen;
  unsigned char *comp;//bgzf blocks that are not written yet
  size_t compLen;
  size_t compCap;
  int64_t written;//bytes in the file
};

static void buf_init(bgzf_buf &b,const char *fname,size_t compCap)
{
  b.fname = strdup(fname);
  b.raw = new unsigned char[BGZF_BLOCK_SIZE];
  b.rawLen = 0;
  b.comp = new unsigned char[compCap];
  b.compLen = 0;
  b.compCap = compCap;
  b.written = 0;
  FILE *fp = fopen(fname,"wb");//a new empty file
  if(fp==NULL){
    fprintf(stderr,"\t-> Problem opening \'%s\' for writing: %s\n",fname,strerror(errno));
    exit(1);
  }
  fclose(fp);
}

static void buf_destroy(bgzf_buf &b)
{
  free(b.fname);
  delete [] b.raw;
  delete [] b.comp;
}

//append the bgzf blocks in the buffer to the file
static void buf_write(bgzf_buf &b)
{
  if(b.compLen==0)
    return;
  FILE *fp = fopen(b.fname,"ab");
  if(fp==NULL||fwrite(b.comp,1,b.compLen,fp)!=b.compLen||fclose(fp)!=0){
    fprintf(stderr,"\t-> Problem writing \'%s\': %s\n",b.fname,strerror(errno));
    exit(1);
  }
  b.written += b.compLen;
  b.compLen = 0;
}

//make a bgzf block of the data in raw, with len 0 it is the EOF block
static void buf_compress(bgzf_buf &b,int eof=0)
{
  if(b.rawLen==0&&!eof)
    return;
  if(b.compCap-b.compLen<BGZF_MAX_BLOCK_SIZE)
    buf_write(b);
  size_t dlen = BGZF_MAX_BLOCK_SIZE;
  if(bgzf_compress(b.comp+b.compLen,&dlen,b.raw,b.rawLen,-1)!=0){
    fprintf(stderr,"\t-> Problem compressing the data of \'%s\'\n",b.fname);
    exit(1);
  }
  b.compLen += dlen;
  b.rawLen = 0;
}

static void buf_put(bgzf_buf &b,const void *data,size_t len)
{
  const unsigned char *d = (const unsigned char *)data;
  while(len>0){
    size_t n = std::min(len,(size_t)BGZF_BLOCK_SIZE-b.rawLen);
    memcpy(b.raw+b.rawLen,d,n);
    b.rawLen += n;
    d += n;
    len -= n;
    if(b.rawLen==BGZF_BLOCK_SIZE)
      buf_compress(b);
  }
}

//the virtual offset of the next data, after a bgzf block ends
static int64_t buf_tell(bgzf_buf &b)
{
  return (b.written+b.compLen)<<16;
}

//a chromosome in the .saf.idx of a block
struct idx_entry{
  char *chr;
  size_t nSites;
  size_t sumBand;
  int64_t pos;
  int64_t saf;
};

//a block of a population
struct block_out{
  bgzf_buf saf;
  bgzf_buf pos;
  std::vector<idx_entry> idx;//the last one is the chromosome that is written, if open
  int open;
};

//How the memory of -maxmem is used: the blocks have buffers for their output, and the sites are read
//in pieces of at most nPiece sites
struct shuffle_mem{
  size_t cSaf;//the compressed buffer of the .saf.gz of a block of a population
  size_t cPos;//and of its .saf.pos.gz
  double writeBytes;//all the buffers of the blocks
  size_t chunkLen;//values in a chunk of rows (Matrix::chunkLen)
  size_t nPiece;//sites in a piece
  double readBytes;//most memory for a piece
};

//bytes for the rows of n sites of chromosome d of population pp
static double row_bytes(persaf *pp,const datum &d,size_t n)
{
  double band = pp->nChr+1;//safv3 has no bands
  if(pp->version==3&&d.nSites>0)
    band = (double)d.sumBand/d.nSites;
  //the values and the band of a site, 10% more as the bands differ along a chromosome. And its
  //pointer in Matrix::mat and position in posiG
  return n*(1.1*(band+2)*sizeof(float)+sizeof(float*)+sizeof(int));
}

//the reader holds the positions (an int) and a keep flag (a char) of all sites of the chromosome
//that is read in each population, and with more populations or -sites a flag for each position
static double chr_bytes(std::vector<persaf *> &saf,args *arg,const char *chr)
{
  double ret = 0;
  for(size_t i=0;i<saf.size();i++){
    myMap::iterator it = saf[i]->mm.find((char*)chr);
    if(it!=saf[i]->mm.end())
      ret += it->second.nSites*(sizeof(int)+sizeof(char))*(i==0&&(saf.size()>1||arg->fl)?1.2:1.0);
  }
  return ret;
}

static shuffle_mem plan_memory(std::vector<persaf *> &saf,args *arg,double maxMem)
{
  shuffle_mem m;
  double nBuf = (double)arg->nBlocks*saf.size();
  double maxBytes = maxMem*1024*1024*1024;
  //the uncompressed bgzf block of each of the two files, and a compressed buffer that is written
  //when it is full. The largest from 8 MB to 1 MB that is at most half of -maxmem
  for(m.cSaf=8<<20; ; m.cSaf/=2){
    m.cPos = m.cSaf/4;
    m.writeBytes = nBuf*(2*BGZF_BLOCK_SIZE+m.cSaf+m.cPos);
    if(m.writeBytes<=maxBytes/2||m.cSaf==1<<20)
      break;
  }
  //a partly filled chunk of rows for each population, at most a quarter of what is left, and the
  //block and order of each site
  size_t longest = 0;
  for(size_t i=0;i<saf.size();i++)
    longest = std::max(longest,saf[i]->nChr+3);
  double left = maxBytes-m.writeBytes;
  m.chunkLen = CHUNKLEN;
  if(left/4<(double)saf.size()*CHUNKLEN*sizeof(float))
    m.chunkLen = left>0?(size_t)(left/4/saf.size()/sizeof(float)):0;
  m.chunkLen = std::max(m.chunkLen,longest);
  double fixed = saf.size()*(double)m.chunkLen*sizeof(float);
  double perSite = sizeof(unsigned short)+sizeof(unsigned);
  double budget = maxBytes-m.writeBytes-fixed;
  size_t minPiece = 10000;
  //a piece is in one chromosome: the largest nPiece with the rows of min(nPiece,nSites) sites of
  //each chromosome in budget
  size_t nPiece = calc_nsites(saf,arg);
  double widest = 0;//bytes of the site of the chromosome with the widest bands
  double mostChr = 0;//the most of chr_bytes
  size_t longestChr = 0;//the most sites of a chromosome, a piece has no more
  for(myMap::iterator it=saf[0]->mm.begin();it!=saf[0]->mm.end();++it){
    if(arg->chooseChr&&strcmp(arg->chooseChr,it->first)!=0)
      continue;
    double bytes = 0;//of a site of this chromosome in all populations
    int inAll = 1;
    for(size_t i=0;i<saf.size();i++){
      myMap::iterator it2 = saf[i]->mm.find(it->first);
      if(it2==saf[i]->mm.end()){
        inAll = 0;
        break;
      }
      bytes += row_bytes(saf[i],it2->second,1);
    }
    bytes += perSite;
    if(!inAll)
      continue;
    double cb = chr_bytes(saf,arg,it->first);
    widest = std::max(widest,bytes);
    mostChr = std::max(mostChr,cb);
    longestChr = std::max(longestChr,(size_t)it->second.nSites);
    if(it->second.nSites*bytes+cb<=budget)
      continue;
    size_t n = budget-cb>0?(size_t)((budget-cb)/bytes):0;
    if(n<nPiece)
      nPiece = n;
  }
  if(nPiece<minPiece&&nPiece<calc_nsites(saf,arg)){
    //a quarter of what is left after the buffers is for the chunks
    double need = m.writeBytes+(minPiece*widest+mostChr)*4/3;
    fprintf(stderr,"\t-> -maxmem %g GB is too little for %d blocks of %lu population(s), it must be at least about %.3f GB (the buffers of the blocks and pieces of %lu sites). Use a larger -maxmem or fewer -nblocks\n",maxMem,arg->nBlocks,saf.size(),need/1073741824.0,minPiece);
    exit(1);
  }
  //Matrix::mat, posiG and the block and order of each site are allocated for nPiece sites
  nPiece = std::min(nPiece,longestChr);
  m.nPiece = nPiece>0?nPiece:1;
  m.nPiece = std::min(m.nPiece,(size_t)UINT_MAX);//the order of the sites of a piece is unsigned
  //the memory of a piece of nPiece sites of the chromosome that needs the most
  m.readBytes = fixed;
  double most = 0;
  for(myMap::iterator it=saf[0]->mm.begin();it!=saf[0]->mm.end();++it){
    if(arg->chooseChr&&strcmp(arg->chooseChr,it->first)!=0)
      continue;
    double bytes = perSite*std::min(m.nPiece,(size_t)it->second.nSites)+chr_bytes(saf,arg,it->first);
    for(size_t i=0;i<saf.size();i++){
      myMap::iterator it2 = saf[i]->mm.find(it->first);
      if(it2!=saf[i]->mm.end())
        bytes += row_bytes(saf[i],it2->second,std::min(m.nPiece,(size_t)it2->second.nSites));
    }
    most = std::max(most,bytes);
  }
  m.readBytes += most;
  return m;
}

//the file of block b of population i
static char *block_name(const char *outname,int i,int b,int digits,const char *ext)
{
  size_t len = strlen(outname)+strlen(ext)+64;
  char *ret = (char*)malloc(len);
  snprintf(ret,len,"%s.pop%d.block%0*d%s",outname,i,digits,b,ext);
  return ret;
}

//the end of the chromosome of a block: its last bgzf block ends here
static void block_close_chr(block_out &o)
{
  if(!o.open)
    return;
  buf_compress(o.saf);
  buf_compress(o.pos);
  o.open = 0;
}

//a piece of sites (of chromosome chr) for the threads, sites order[start[b]..start[b+1]) are of
//block b
struct piece{
  std::vector<persaf *> *saf;
  std::vector<Matrix<float> *> *gls;
  std::vector<block_out> *out;//block b of population i is out[b*nPop+i]
  char *chr;
  int newChr;//the chromosome of this piece is not the one of the last piece
  unsigned *order;
  size_t *start;
  int nBlocks;
  int nThreads;
};

struct piece_thread{
  piece *p;
  int t;
};

static void *write_piece(void *arg)
{
  piece_thread *pt = (piece_thread *)arg;
  piece &p = *pt->p;
  size_t nPop = p.saf->size();
  extern int **posiG;
  for(int b=pt->t;b<p.nBlocks;b+=p.nThreads){
    for(size_t i=0;i<nPop;i++){
      block_out &o = (*p.out)[b*nPop+i];
      if(p.newChr)
        block_close_chr(o);
      if(p.start[b]==p.start[b+1])
        continue;
      if(!o.open){
        idx_entry e;
        e.chr = p.chr;
        e.nSites = e.sumBand = 0;
        e.pos = buf_tell(o.pos);
        e.saf = buf_tell(o.saf);
        o.idx.push_back(e);
        o.open = 1;
      }
      idx_entry &e = o.idx.back();
      Matrix<float> *m = (*p.gls)[i];
      for(size_t k=p.start[b];k<p.start[b+1];k++){
        size_t s = p.order[k];
        float *row = m->mat[s];
        int band[2] = {(int)row[0],(int)row[1]};
        buf_put(o.saf,band,sizeof(band));
        buf_put(o.saf,row+2,band[1]*sizeof(float));
        buf_put(o.pos,&posiG[i][s],sizeof(int));
        e.sumBand += band[1];
      }
      e.nSites += p.start[b+1]-p.start[b];
    }
  }
  return NULL;
}

static void run_threads(piece &p)
{
  std::vector<pthread_t> th(p.nThreads);
  std::vector<piece_thread> pt(p.nThreads);
  for(int t=0;t<p.nThreads;t++){
    pt[t].p = &p;
    pt[t].t = t;
    if(pthread_create(&th[t],NULL,write_piece,&pt[t])!=0){
      fprintf(stderr,"\t-> Problem starting a thread\n");
      exit(1);
    }
  }
  for(int t=0;t<p.nThreads;t++)
    pthread_join(th[t],NULL);
}

//the end of all blocks: the EOF blocks, the .saf.idx files and the lists
static void finish_blocks(std::vector<block_out> &out,std::vector<persaf *> &saf,args *arg,int digits)
{
  size_t nPop = saf.size();
  for(int b=0;b<arg->nBlocks;b++)
    for(size_t i=0;i<nPop;i++){
      block_out &o = out[b*nPop+i];
      block_close_chr(o);
      buf_compress(o.saf,1);
      buf_compress(o.pos,1);
      buf_write(o.saf);
      buf_write(o.pos);
      char *fname = block_name(arg->outname,i,b,digits,".saf.idx");
      FILE *fp = fopen(fname,"wb");
      if(fp==NULL){
        fprintf(stderr,"\t-> Problem opening \'%s\' for writing: %s\n",fname,strerror(errno));
        exit(1);
      }
      char magic[8] = "safv4";
      fwrite(magic,1,8,fp);
      size_t nChr = saf[i]->nChr;
      fwrite(&nChr,sizeof(size_t),1,fp);
      for(size_t c=0;c<o.idx.size();c++){
        idx_entry &e = o.idx[c];
        size_t clen = strlen(e.chr);
        fwrite(&clen,sizeof(size_t),1,fp);
        fwrite(e.chr,1,clen,fp);
        fwrite(&e.nSites,sizeof(size_t),1,fp);
        fwrite(&e.sumBand,sizeof(size_t),1,fp);
        fwrite(&e.pos,sizeof(int64_t),1,fp);
        fwrite(&e.saf,sizeof(int64_t),1,fp);
      }
      if(fclose(fp)!=0){
        fprintf(stderr,"\t-> Problem writing \'%s\': %s\n",fname,strerror(errno));
        exit(1);
      }
      free(fname);
    }
  //the lists, with how the blocks were made in the first line
  for(size_t i=0;i<nPop;i++){
    size_t len = strlen(arg->outname)+64;
    char *fname = (char*)malloc(len);
    snprintf(fname,len,"%s.pop%lu.list",arg->outname,i);
    FILE *fp = fopen(fname,"w");
    if(fp==NULL){
      fprintf(stderr,"\t-> Problem opening \'%s\' for writing: %s\n",fname,strerror(errno));
      exit(1);
    }
    fprintf(fp,"# realSFS shuffle -nblocks %d -seed %ld",arg->nBlocks,arg->seed);
    if(arg->chooseChr){
      fprintf(fp," -r %s",arg->chooseChr);
      if(arg->start!=-1||arg->stop!=-1)
        fprintf(fp,":%d-%d",arg->start+1,arg->stop);
    }
    if(arg->fl)
      fprintf(fp," -sites (given)");
    fprintf(fp,": population %lu of %lu, %s\n",i,nPop,saf[i]->fname);
    for(int b=0;b<arg->nBlocks;b++){
      char *name = block_name(arg->outname,i,b,digits,".saf.idx");
      fprintf(fp,"%s\n",name);
      free(name);
    }
    if(fclose(fp)!=0){
      fprintf(stderr,"\t-> Problem writing \'%s\': %s\n",fname,strerror(errno));
      exit(1);
    }
    fprintf(stderr,"\t-> The blocks of population %lu are listed in %s\n",i,fname);
    free(fname);
  }
}

int main_shuffle(int argc,char **argv)
{
  if(argc==0){
    shuffle_usage();
    return 0;
  }
  //only these options, the others of realSFS don't apply. -maxmem is only of shuffle, the rest is
  //read by getArgs
  const char *withValue[] = {"-outname","-nblocks","-seed","-P","-cores","-r","-sites","-v",NULL};
  double maxMem = 8;
  std::vector<char *> rest;
  for(int i=0;i<argc;i++){
    if(!strcasecmp(argv[i],"-maxmem")){
      if(i+1==argc){
        fprintf(stderr,"\t-> Option -maxmem needs a value\n");
        exit(1);
      }
      char *end = NULL;
      maxMem = strtod(argv[++i],&end);
      if(*end!='\0'||!(maxMem>0)){
        fprintf(stderr,"\t-> -maxmem must be a number of GB larger than 0, not \'%s\'\n",argv[i]);
        exit(1);
      }
      continue;
    }
    if(argv[i][0]=='-'){
      int ok = 0;
      for(int j=0;withValue[j];j++)
        if(!strcasecmp(argv[i],withValue[j]))
          ok = 1;
      if(!ok){
        fprintf(stderr,"\t-> %s is not an option of realSFS shuffle\n",argv[i]);
        shuffle_usage();
        exit(1);
      }
    }
    rest.push_back(argv[i]);
  }
  rest.push_back(NULL);
  args *arg = getArgs(rest.size()-1,rest.data());
  std::vector<persaf *> &saf = arg->saf;
  if(saf.size()==0){
    fprintf(stderr,"\t-> Must supply at least one saf.idx file\n");
    exit(1);
  }
  if(arg->outname==NULL){
    fprintf(stderr,"\t-> Must supply -outname\n");
    exit(1);
  }
  if(arg->nBlocks<1||arg->nBlocks>65535){
    fprintf(stderr,"\t-> -nblocks must be from 1 to 65535, not %d\n",arg->nBlocks);
    exit(1);
  }
  make_dirs(arg->outname);
  check_disk(saf,arg);
  //the positions are read, also for one population, they are written to the blocks
  for(size_t i=0;i<saf.size();i++)
    saf[i]->kind = 2;
  unsigned long seed = (unsigned long)arg->seed;//as window EM

  shuffle_mem mem = plan_memory(saf,arg,maxMem);
  fprintf(stderr,"\t-> realSFS shuffle: %d blocks, seed %ld, -maxmem %g GB: pieces of at most %lu sites (about %.2f GB), buffers of the blocks about %.2f GB\n",arg->nBlocks,arg->seed,maxMem,mem.nPiece,mem.readBytes/1073741824.0,mem.writeBytes/1073741824.0);

  std::vector<Matrix<float> *> gls;
  for(size_t i=0;i<saf.size();i++){
    gls.push_back(alloc<float>(mem.nPiece,saf[i]->nChr+1));
    gls.back()->chunks = new std::vector<float*>;
    gls.back()->chunkLen = mem.chunkLen;
  }
  setGloc(saf,mem.nPiece);
  //the files of the blocks, each starts with the magic in its own bgzf block
  int digits = 3;
  for(int b=arg->nBlocks-1;b>=1000;b/=10)
    digits++;
  size_t nPop = saf.size();
  std::vector<block_out> out(arg->nBlocks*nPop);
  for(int b=0;b<arg->nBlocks;b++)
    for(size_t i=0;i<nPop;i++){
      block_out &o = out[b*nPop+i];
      char *fname = block_name(arg->outname,i,b,digits,".saf.gz");
      buf_init(o.saf,fname,mem.cSaf);
      free(fname);
      fname = block_name(arg->outname,i,b,digits,".saf.pos.gz");
      buf_init(o.pos,fname,mem.cPos);
      free(fname);
      o.open = 0;
      char magic[8] = "safv4";
      buf_put(o.saf,magic,8);
      buf_put(o.pos,magic,8);
      buf_compress(o.saf);
      buf_compress(o.pos);
    }

  unsigned short *blk = new unsigned short[mem.nPiece];
  unsigned *order = new unsigned[mem.nPiece];
  std::vector<size_t> start(arg->nBlocks+1);
  std::vector<size_t> nSites(arg->nBlocks,0);
  piece p;
  p.saf = &saf;
  p.gls = &gls;
  p.out = &out;
  p.chr = NULL;
  p.order = order;
  p.nBlocks = arg->nBlocks;
  p.nThreads = std::max(1,std::min(arg->nThreads,arg->nBlocks));
  size_t g = 0;//the number of the next site, over all pieces
  char *curChr = NULL;//set by readdata when it starts a chromosome
  //every piece is in one chromosome: it is the sites of one call of readdata
  while(1){
    int ret = readdata(saf,gls,mem.nPiece,arg->chooseChr,arg->start,arg->stop,NULL,&curChr,arg->fl,0,0);
    size_t n = gls[0]->x;
    if(n==0){
      if(ret==-3||(ret==-2&&arg->chooseChr!=NULL))
        break;
      continue;
    }
    //the sites of each block, in the order they are read (a counting sort)
    std::fill(start.begin(),start.end(),0);
    for(size_t s=0;s<n;s++){
      blk[s] = site_block(seed,g+s,arg->nBlocks);
      start[blk[s]+1]++;
      nSites[blk[s]]++;
    }
    for(int b=0;b<arg->nBlocks;b++)
      start[b+1] += start[b];
    std::vector<size_t> at(start.begin(),start.end()-1);
    for(size_t s=0;s<n;s++)
      order[at[blk[s]]++] = s;
    char *chr = arg->chooseChr?arg->chooseChr:curChr;
    p.newChr = p.chr!=NULL&&strcmp(p.chr,chr)!=0;
    p.chr = chr;
    p.start = start.data();
    run_threads(p);
    g += n;
    for(size_t i=0;i<gls.size();i++)
      gls[i]->x = 0;
  }
  fprintf(stderr,"\n");
  if(g==0){
    fprintf(stderr,"\t-> No sites to use, will exit\n");
    exit(1);
  }
  //realSFS can't read a saf file without sites (it hangs), so no block may be empty
  for(int b=0;b<arg->nBlocks;b++)
    if(nSites[b]==0){
      fprintf(stderr,"\t-> -nblocks %d is too many for %lu sites, block %d has no sites. Use fewer -nblocks, will exit\n",arg->nBlocks,g,b);
      exit(1);
    }
  finish_blocks(out,saf,arg,digits);
  size_t mn = nSites[0],mx = nSites[0];
  for(int b=0;b<arg->nBlocks;b++){
    mn = std::min(mn,nSites[b]);
    mx = std::max(mx,nSites[b]);
  }
  fprintf(stderr,"\t-> %lu sites in %d blocks, from %lu to %lu sites in a block\n",g,arg->nBlocks,mn,mx);
  for(size_t k=0;k<out.size();k++){
    buf_destroy(out[k].saf);
    buf_destroy(out[k].pos);
  }
  delete [] blk;
  delete [] order;
  delGloc(saf,mem.nPiece);
  destroy(gls,mem.nPiece);
  destroy_args(arg);
  return 0;
}

//The first line of a list of the blocks of realSFS shuffle is
//# realSFS shuffle -nblocks N -seed S[ -r REGION][ -sites (given)]: population i of n, INPUT
int shuffle_list_read(const char *fname,shuffle_list &l)
{
  if(strchr(fname,','))
    return 0;
  FILE *fp = fopen(fname,"r");
  if(fp==NULL)
    return 0;
  char *line = NULL;
  size_t n = 0;
  ssize_t len;
  int ret = 0;
  if(getline(&line,&n,fp)>0&&sscanf(line,"# realSFS shuffle -nblocks %d -seed %ld",&l.nBlocks,&l.seed)==2){
    char *p = strstr(line,": population ");
    if(p==NULL||sscanf(p,": population %d of %d",&l.pop,&l.nPop)!=2){
      fprintf(stderr,"\t-> The first line of the list of blocks \'%s\' is broken\n",fname);
      exit(1);
    }
    l.files.clear();
    while((len=getline(&line,&n,fp))!=-1){
      char *b = line;
      while(*b==' '||*b=='\t')
        b++;
      char *e = line+len;
      while(e>b&&(e[-1]=='\n'||e[-1]=='\r'||e[-1]==' '||e[-1]=='\t'))
        e--;
      *e = '\0';
      if(*b!='\0'&&*b!='#')
        l.files.push_back(b);
    }
    if((int)l.files.size()!=l.nBlocks){
      fprintf(stderr,"\t-> The list of blocks \'%s\' has %lu blocks, not %d\n",fname,l.files.size(),l.nBlocks);
      exit(1);
    }
    ret = 1;
  }
  free(line);
  fclose(fp);
  return ret;
}

//a chromosome in the .saf.idx of a block
struct idx_chr{
  std::string chr;
  size_t nSites;
  size_t sumBand;
  int64_t saf;
};

//the chromosomes of the .saf.idx fname (from realSFS shuffle, so safv4)
static std::vector<idx_chr> read_idx(const char *fname,size_t nChr)
{
  FILE *fp = fopen(fname,"rb");
  char magic[8];
  size_t n;
  if(fp==NULL||fread(magic,1,8,fp)!=8||memcmp(magic,"safv4",5)!=0||fread(&n,sizeof(size_t),1,fp)!=1){
    fprintf(stderr,"\t-> Problem reading the block \'%s\', it is not a safv4 index file\n",fname);
    exit(1);
  }
  if(n!=nChr){
    fprintf(stderr,"\t-> The block \'%s\' has nChr %lu, not %lu as block 0\n",fname,n,nChr);
    exit(1);
  }
  std::vector<idx_chr> ret;
  size_t clen;
  while(fread(&clen,sizeof(size_t),1,fp)==1){
    idx_chr c;
    c.chr.resize(clen);
    int64_t pos;
    if(fread(&c.chr[0],1,clen,fp)!=clen||fread(&c.nSites,sizeof(size_t),1,fp)!=1||fread(&c.sumBand,sizeof(size_t),1,fp)!=1||fread(&pos,sizeof(int64_t),1,fp)!=1||fread(&c.saf,sizeof(int64_t),1,fp)!=1){
      fprintf(stderr,"\t-> Problem reading the block \'%s\'\n",fname);
      exit(1);
    }
    ret.push_back(c);
  }
  fclose(fp);
  return ret;
}

struct shuffle_blocks{
  std::vector<shuffle_list> lists;//of each population
  int nBlocks;
  size_t nPop;
  int nThreads;
  std::vector<size_t> nChr;//of each population
  std::vector<size_t> blockSites;//sites of block b
  std::vector<int64_t> start;//where the sites of block b of population i start in its .saf.gz: start[b*nPop+i]
  size_t nSites;
  //two blocks in memory: the one of the em step, and the next one, read by the thread th
  std::vector<Matrix<float> *> slot[2];
  int slotBlock[2];//the block in each slot, -1 for none
  pthread_t th;
  int running;
  int loadBlock,loadSlot;
};

//read block b into slot s: the sites in the order of the file, as window EM puts them in a block
//when it reads the saf files, and exp of the values (with exp_master, as main_opt)
static void load_block(shuffle_blocks *sb,int b,int s)
{
  sb->slotBlock[s] = -1;
  for(size_t i=0;i<sb->nPop;i++){
    Matrix<float> *m = sb->slot[s][i];
    m->x = 0;
    m->chunkAt = 0;
    m->chunkUsed = 0;
    std::string fname = sb->lists[i].files[b];
    fname.replace(fname.size()-3,3,"gz");
    BGZF *fp = bgzf_open(fname.c_str(),"r");
    if(fp==NULL){
      fprintf(stderr,"\t-> Problem opening \'%s\'\n",fname.c_str());
      exit(1);
    }
    if(sb->nThreads>1&&bgzf_mt(fp,sb->nThreads,256)!=0){
      fprintf(stderr,"\t-> Problem using threads for reading \'%s\'\n",fname.c_str());
      exit(1);
    }
    my_bgzf_seek(fp,sb->start[b*sb->nPop+i],SEEK_SET);
    for(size_t k=0;k<sb->blockSites[b];k++){
      int band[2];
      my_bgzf_read(fp,band,sizeof(band));
      if(band[0]<0||band[1]<=0||band[0]+band[1]>(int)sb->nChr[i]+1){
        fprintf(stderr,"\t-> Problem with \'%s\': band start %d and length %d don't fit in the %lu values of nChr %lu, the file is broken\n",fname.c_str(),band[0],band[1],sb->nChr[i]+1,sb->nChr[i]);
        exit(1);
      }
      mat_grow(m);
      float *row = row_room(m);
      my_bgzf_read(fp,row+2,band[1]*sizeof(float));
      row[0] = band[0];
      row[1] = band[1];
      row_keep(m,band[1]);
      m->mat[m->x++] = row;
    }
    bgzf_close(fp);
  }
  exp_master<float>(sb->slot[s],sb->blockSites[b],sb->nThreads);
  sb->slotBlock[s] = b;
}

static void *load_thread(void *p)
{
  shuffle_blocks *sb = (shuffle_blocks *)p;
  load_block(sb,sb->loadBlock,sb->loadSlot);
  return NULL;
}

shuffle_blocks *shuffle_blocks_open(args *arg)
{
  shuffle_blocks *sb = new shuffle_blocks;
  sb->nPop = arg->shuffled.size();
  sb->nThreads = arg->nThreads;
  for(size_t i=0;i<sb->nPop;i++){
    shuffle_list l;
    shuffle_list_read(arg->shuffled[i],l);
    sb->lists.push_back(l);
    sb->nChr.push_back(arg->saf[i]->nChr);
  }
  sb->nBlocks = sb->lists[0].nBlocks;
  sb->nSites = 0;
  //the populations must have the same chromosomes with the same sites in every block
  for(int b=0;b<sb->nBlocks;b++){
    std::vector<idx_chr> c0;
    for(size_t i=0;i<sb->nPop;i++){
      std::vector<idx_chr> c = read_idx(sb->lists[i].files[b].c_str(),sb->nChr[i]);
      if(c.size()==0){
        fprintf(stderr,"\t-> The block \'%s\' has no sites\n",sb->lists[i].files[b].c_str());
        exit(1);
      }
      if(i==0)
        c0 = c;
      int same = c.size()==c0.size();
      for(size_t k=0;same&&k<c.size();k++)
        same = c[k].chr==c0[k].chr&&c[k].nSites==c0[k].nSites;
      if(!same){
        fprintf(stderr,"\t-> The blocks \'%s\' and \'%s\' don't have the same sites\n",sb->lists[0].files[b].c_str(),sb->lists[i].files[b].c_str());
        exit(1);
      }
      sb->start.push_back(c[0].saf);
    }
    size_t n = 0;
    for(size_t k=0;k<c0.size();k++)
      n += c0[k].nSites;
    sb->blockSites.push_back(n);
    sb->nSites += n;
  }
  for(int s=0;s<2;s++){
    for(size_t i=0;i<sb->nPop;i++){
      Matrix<float> *m = alloc<float>(1,sb->nChr[i]+1);
      m->chunks = new std::vector<float*>;
      m->chunkLen = BLOCKCHUNKLEN;
      sb->slot[s].push_back(m);
    }
    sb->slotBlock[s] = -1;
  }
  sb->running = 0;
  fprintf(stderr,"\t-> Window EM from the %d blocks of realSFS shuffle (-seed %ld) in %s ...: %lu sites, one block at a time\n",sb->nBlocks,arg->seed,arg->shuffled[0],sb->nSites);
  return sb;
}

int shuffle_blocks_n(shuffle_blocks *sb)
{
  return sb->nBlocks;
}

size_t shuffle_blocks_sites(shuffle_blocks *sb)
{
  return sb->nSites;
}

std::vector<Matrix<float> *> &shuffle_blocks_get(shuffle_blocks *sb,int b)
{
  if(sb->running){
    pthread_join(sb->th,NULL);
    sb->running = 0;
  }
  int s = sb->slotBlock[0]==b?0:sb->slotBlock[1]==b?1:-1;
  if(s==-1){
    s = 0;
    load_block(sb,b,s);
  }
  //the next block in the other slot, its block was used by the em step before this one
  int next = (b+1)%sb->nBlocks;
  if(next!=b&&sb->slotBlock[1-s]!=next){
    sb->loadBlock = next;
    sb->loadSlot = 1-s;
    if(pthread_create(&sb->th,NULL,load_thread,sb)!=0){
      fprintf(stderr,"\t-> Problem starting a thread\n");
      exit(1);
    }
    sb->running = 1;
  }
  return sb->slot[s];
}

void shuffle_blocks_close(shuffle_blocks *sb)
{
  if(sb->running)
    pthread_join(sb->th,NULL);
  for(int s=0;s<2;s++)
    for(size_t i=0;i<sb->slot[s].size();i++)
      destroy(sb->slot[s][i],sb->slot[s][i]->x);
  delete sb;
}
