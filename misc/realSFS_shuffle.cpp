//realSFS shuffle: put the sites of one or more populations in -nblocks blocks at random, with the
//rule of window EM (-em window): site number g (counted over the sites that are used, in the order
//they are read) goes in block site_block(seed,g,nblocks). So with the same -seed the blocks hold the
//same sites as the blocks window EM makes in memory.
//The sites are read in pieces, so the memory is bounded by -maxmem.
#include <cerrno>
#include <cmath>
#include <vector>
#include <sys/stat.h>
#include <sys/statvfs.h>
#include "realSFS_args.h"
#include "realSFS_shared.h"
#include "realSFS_shuffle.h"
extern int howOften;
#include "multisafreader.hpp"
#include "Matrix.hpp"

static void shuffle_usage()
{
  fprintf(stderr,"\t-> realSFS shuffle pop1.saf.idx [pop2.saf.idx [pop3.saf.idx]] -outname X [options]\n");
  fprintf(stderr,"\t-> Puts the sites in -nblocks blocks at random, as window EM (-em window) does, with the same\n");
  fprintf(stderr,"\t-> -seed the blocks hold the same sites. Only the sites in all populations are used\n");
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
    if(inAll)
      widest = std::max(widest,bytes);
    if(!inAll||it->second.nSites*bytes<=budget)
      continue;
    size_t n = budget>0?(size_t)(budget/bytes):0;
    if(n<nPiece)
      nPiece = n;
  }
  if(nPiece<minPiece&&nPiece<calc_nsites(saf,arg)){
    double need = (m.writeBytes+saf.size()*(double)longest*sizeof(float)+minPiece*widest)*4/3;
    fprintf(stderr,"\t-> -maxmem %g GB is too little for %d blocks of %lu population(s), it must be at least about %.3f GB (the buffers of the blocks and pieces of %lu sites). Use a larger -maxmem or fewer -nblocks\n",maxMem,arg->nBlocks,saf.size(),need/1073741824.0,minPiece);
    exit(1);
  }
  m.nPiece = nPiece>0?nPiece:1;
  //the memory of a piece of nPiece sites of the chromosome with the widest bands
  m.readBytes = fixed;
  double most = 0;
  for(myMap::iterator it=saf[0]->mm.begin();it!=saf[0]->mm.end();++it){
    double bytes = perSite*std::min(m.nPiece,(size_t)it->second.nSites);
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
  unsigned short *blk = new unsigned short[mem.nPiece];
  std::vector<size_t> nSites(arg->nBlocks,0);
  size_t g = 0;//the number of the next site, over all pieces
  //every piece is in one chromosome: it is the sites of one call of readdata
  while(1){
    char *curChr = NULL;
    int ret = readdata(saf,gls,mem.nPiece,arg->chooseChr,arg->start,arg->stop,NULL,&curChr,arg->fl,0,0);
    size_t n = gls[0]->x;
    if(n==0){
      if(ret==-3||(ret==-2&&arg->chooseChr!=NULL))
        break;
      continue;
    }
    for(size_t s=0;s<n;s++){
      blk[s] = site_block(seed,g+s,arg->nBlocks);
      nSites[blk[s]]++;
    }
    g += n;
    for(size_t i=0;i<gls.size();i++)
      gls[i]->x = 0;
  }
  fprintf(stderr,"\n");
  size_t mn = nSites[0],mx = nSites[0];
  for(int b=0;b<arg->nBlocks;b++){
    fprintf(stdout,"%d\t%lu\n",b,nSites[b]);
    mn = std::min(mn,nSites[b]);
    mx = std::max(mx,nSites[b]);
  }
  fprintf(stderr,"\t-> %lu sites in %d blocks, from %lu to %lu sites in a block\n",g,arg->nBlocks,mn,mx);

  delete [] blk;
  delGloc(saf,mem.nPiece);
  destroy(gls,mem.nPiece);
  destroy_args(arg);
  return 0;
}
