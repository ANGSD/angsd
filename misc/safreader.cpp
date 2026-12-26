#include <sys/stat.h>
#include <htslib/bgzf.h>
#include <htslib/thread_pool.h>
#include <zlib.h>
#include "safreader.h"
#include "misc.h"


void destroy(myMap &mm)
{
  for(myMap::iterator it=mm.begin();it!=mm.end();++it)
    free(it->first);
  mm.clear();
}

void persaf_destroy(persaf *pp)
{
  //  fprintf(stderr,"pp:%p pp->pos:%p\n",pp,pp->pos);
  if(pp)
  {
    //pp->pos and pp->saf are one of poss and safs
    for(size_t i=0;i<pp->poss.size();i++)
      if(pp->poss[i])
        bgzf_close(pp->poss[i]);
    for(size_t i=0;i<pp->safs.size();i++)
      if(pp->safs[i])
        bgzf_close(pp->safs[i]);
    for(size_t i=0;i<pp->fnames.size();i++)
      free(pp->fnames[i]);
    destroy(pp->mm);
    if(pp->ppos)
      delete [] pp->ppos;
    keep_destroy(pp->toKeep);
    free(pp->fname);
    delete pp;
  }
}

static hts_tpool *persaf_pool = NULL;

static void bgzf_read_threads(BGZF *fp, const char *fname)
{
  //htslib's reader thread stops at a read error, and a later seek then waits for it forever.
  //A truncated file (no EOF block) is read without threads, so it gives the usual error
  if(bgzf_check_EOF(fp)!=1)
    return;
  //the reader thread starts at the current block, so seek back to where we are
  int64_t off = bgzf_tell(fp);
  if(bgzf_thread_pool(fp, persaf_pool, 256) != 0 || bgzf_seek(fp, off, SEEK_SET) < 0){
    fprintf(stderr,"[persaf::persaf_set_threads] Problem using threads for reading: %s\n",fname);
    exit(1);
  }
}

static void persaf_pool_init(int nThreads)
{
  if(persaf_pool==NULL){
    persaf_pool = hts_tpool_init(nThreads);
    if(persaf_pool==NULL){
      fprintf(stderr,"[persaf::persaf_set_threads] Problem making a pool of %d threads\n",nThreads);
      exit(1);
    }
  }
}

void persaf_write_threads(BGZF *fp, const char *fname, int nThreads)
{
  if(fp==NULL||nThreads<2)
    return;
  persaf_pool_init(nThreads);
  if(bgzf_thread_pool(fp, persaf_pool, 256) != 0){
    fprintf(stderr,"[persaf::persaf_write_threads] Problem using threads for writing: %s\n",fname);
    exit(1);
  }
}

void persaf_set_threads(persaf *pp, int nThreads)
{
  if(pp==NULL||nThreads<2)
    return;
  persaf_pool_init(nThreads);
  for(size_t i=0;i<pp->safs.size();i++){
    if(pp->safs[i])
      bgzf_read_threads(pp->safs[i], pp->fnames[i]);
    if(pp->poss[i])
      bgzf_read_threads(pp->poss[i], pp->fnames[i]);
  }
}

void persaf_select(persaf *pp, const datum &d)
{
  ASSERT(d.file>=0&&d.file<(int)pp->safs.size());
  pp->saf = pp->safs[d.file];
  pp->pos = pp->poss[d.file];
}

void persaf_threads_destroy()
{
  if(persaf_pool)
    hts_tpool_destroy(persaf_pool);
  persaf_pool = NULL;
}

void writesaf_header(FILE *fp, persaf *pp)
{
  if(pp->version==2)
    fprintf(fp,"\t\tInformation from index file: nChr:%lu nSites:%lu\n", pp->nChr, pp->nSites);
  if(pp->version==3)
    fprintf(fp,"\t\tInformation from index file: nChr:%lu nSites:%lu sumBand: %lu\n", pp->nChr, pp->nSites,pp->sumBand);
      
  int i=0;
  for(myMap::const_iterator it=pp->mm.begin();it!=pp->mm.end();++it)
  {
    datum d = it->second;
    if(pp->version==2)
      fprintf(fp,"\t\t%d\t%s\t%zu\t%ld\t%ld\n",i++,it->first,d.nSites,(long int)d.pos,(long int)d.saf);
    if(pp->version==3)
      fprintf(fp,"\t\t%d\t%s\t%zu\t%lu\t%ld\t%ld\n",i++,it->first,d.nSites,d.sumBand,(long int)d.pos,(long int)d.saf);
  }
}

/*
  Checks the 8 byte magic value
  - return 0 if it is old format (or not a saf file)
  - return 1 if safv2
  - return 2 if safv3
  - return 3 if safv4
*/
static int magic_version(const char *buf)
{
  if(0==memcmp(buf,"safv2",6))
    return 1;
  else if(0==memcmp(buf,"safv3",6))
    return 2;
  else if(0==memcmp(buf,"safv4",6))
    return 3;
  else
    return 0;
}

//version of a .saf.gz or .saf.pos.gz file (the magic value after decompression)
int safversion(const char *fname)
{
  gzFile gz=Z_NULL;
  gz = gzopen(fname,"r");
  if(gz==Z_NULL){
    fprintf(stderr,"\t-> Problem opening file: \'%s\'\n",fname);
    exit(1);
  }
  char buf[8] = {0};
  int n = gzread(gz,buf,8*sizeof(char));
  gzclose(gz);
  if(n!=8)
    return 0;
  return magic_version(buf);
}

static int ends_with(const char *s, const char *end)
{
  size_t a = strlen(s), b = strlen(end);
  return a>=b && strcmp(s+a-b,end)==0;
}

/*
  The .saf.idx files of fname: fname itself if it ends with idx, the parts of a comma separated list,
  or else the lines of a text file (empty lines and lines starting with # are skipped).
  Paths in a text file are used as they are, so relative paths are relative to where realSFS runs.
*/
static std::vector<char*> saf_filelist(const char *fname)
{
  std::vector<char*> ret;
  if(strchr(fname,',')){
    char *tmp = strdup(fname);
    for(char *tok=strtok(tmp,",");tok;tok=strtok(NULL,","))
      ret.push_back(strdup(tok));
    free(tmp);
    if(ret.size()==0){
      fprintf(stderr, "[persaf::persaf_init] '%s' doesn't contain any saf index files\n", fname);
      exit(1);
    }
    return ret;
  }
  if(ends_with(fname,"idx")){
    ret.push_back(strdup(fname));
    return ret;
  }
  if(ends_with(fname,".gz")){
    fprintf(stderr, "[persaf::persaf_init] '%s' is not a saf index file, give the .saf.idx file\n", fname);
    exit(1);
  }
  FILE *fp = fopen(fname,"r");
  if(fp==NULL){
    fprintf(stderr, "[persaf::persaf_init] Problem opening file: '%s'\n", fname);
    exit(1);
  }
  //a saf index file under another name: its .saf.gz and .saf.pos.gz can't be found from the name
  char magic[8] = {0};
  if(fread(magic,1,8,fp)==8&&magic_version(magic)!=0){
    fprintf(stderr, "[persaf::persaf_init] \'%s\' is not a saf index file, give the .saf.idx file\n", fname);
    exit(1);
  }
  rewind(fp);
  char *line = NULL;
  size_t n = 0;
  ssize_t len;
  int lineno = 0;
  while((len=getline(&line,&n,fp))!=-1){
    lineno++;
    char *b = line;
    while(*b==' '||*b=='\t')
      b++;
    char *e = line+len;
    while(e>b&&(e[-1]=='\n'||e[-1]=='\r'||e[-1]==' '||e[-1]=='\t'))
      e--;
    *e = '\0';
    if(*b=='\0'||*b=='#')
      continue;
    if(!ends_with(b,"idx")){
      fprintf(stderr, "[persaf::persaf_init] '%s' is not a saf index file or a list of saf index files (line %d is not a .saf.idx file: '%.100s')\n", fname, lineno, b);
      exit(1);
    }
    ret.push_back(strdup(b));
  }
  free(line);
  fclose(fp);
  if(ret.size()==0){
    fprintf(stderr, "[persaf::persaf_init] '%s' doesn't contain any saf index files\n", fname);
    exit(1);
  }
  return ret;
}

//read the index of the saf file fname and open its .saf.gz and .saf.pos.gz as file number fileno of ret
static void persaf_add(persaf *ret, char *fname, int fileno, int verbose)
{
  size_t clen;
  if(!fexists(fname)){
    fprintf(stderr, "[persaf::persaf_init] Problem opening file: \'%s\'\n", fname);
    exit(1);
  }
  //the .saf.gz and .saf.pos.gz names are made by replacing 'idx' at the end
  size_t flen = strlen(fname);
  if(flen<3||strcmp(fname+flen-3,"idx")!=0){
    fprintf(stderr, "[persaf::persaf_init] \'%s\' is not a saf index file, give the .saf.idx file\n", fname);
    exit(1);
  }

  FILE *fp = NULL;
  fp=fopen(fname,"r");
  if(fp==NULL){
    fprintf(stderr, "[persaf::persaf_init] Problem opening file: \'%s\'\n", fname);
    exit(1);
  }

  //the index file isn't compressed, so check the raw bytes (a .saf.gz or
  //.saf.pos.gz also starts with the saf magic value once it's decompressed)
  char buf[8];
  int version = 0;
  if(fread(buf,1,8,fp)!=8 || (version = magic_version(buf))==0){
    fprintf(stderr, "[persaf::persaf_init] \'%s\' is not a saf index file (or it is from an old ANGSD version, then recreate the SAF files), give the .saf.idx file\n", fname);
    exit(1);
  }

  if(verbose)
    fprintf(stderr, "[persaf::persaf_init] Version of %s is %d\n", fname, version);
  if(!(version==2 || version==3)){
    fprintf(stderr,"[persaf::persaf_init] You are using a version of realSFS that is incompatible with the old binary output from ANGSD. Please recreate the SAF files.\n");
    exit(1);
  }

  size_t nChr;
  if(1!=fread(&nChr,sizeof(size_t),1,fp)){
    fprintf(stderr,"[%s.%s():%d] Problem reading data: %s \n",__FILE__,__FUNCTION__,__LINE__,fname);
    exit(1);
  }
  if(fileno==0){
    ret->version = version;
    ret->nChr = nChr;
  }else if(version!=ret->version){
    fprintf(stderr,"[persaf::persaf_init] Different saf versions in the saf files of '%s': %s and %s, will exit\n",ret->fname,ret->fnames[0],fname);
    exit(1);
  }else if(nChr!=ret->nChr){
    fprintf(stderr,"[persaf::persaf_init] Different number of samples in the saf files of '%s': %s has nChr %lu and %s has nChr %lu, will exit\n",ret->fname,ret->fnames[0],ret->nChr,fname,nChr);
    exit(1);
  }

  while(fread(&clen,sizeof(size_t),1,fp))
  {
    char *chr = (char*)malloc(clen+1);
    ASSERT(clen==fread(chr,1,clen,fp));
    chr[clen] = '\0';

    datum d;
    d.nSites = d.sumBand=d.pos=d.saf=0;
    d.file = fileno;
    if(1!=fread(&d.nSites,sizeof(size_t),1,fp)){
      fprintf(stderr,"[%s.%s():%d] Problem reading data: %s \n",__FILE__,__FUNCTION__,__LINE__,fname);
      exit(1);
    }
    ret->nSites += d.nSites;
    if(ret->version==3){
      if(1!=fread(&d.sumBand,sizeof(size_t),1,fp)){
	fprintf(stderr,"[%s.%s():%d] Problem reading data: %s \n",__FILE__,__FUNCTION__,__LINE__,fname);
	exit(1);
      }
      //      fprintf(stderr,"d.sumband: %d\n",d.sumBand);
      ret->sumBand += d.sumBand;
    }
    
    if(1!=fread(&d.pos,sizeof(int64_t),1,fp)){
      fprintf(stderr,"[%s->%s():%d] Problem reading data: %s \n",__FILE__,__FUNCTION__,__LINE__,fname);
      exit(1);
    }
    if(1!=fread(&d.saf,sizeof(int64_t),1,fp)){
      fprintf(stderr,"[%s->%s():%d] Problem reading data: %s \n",__FILE__,__FUNCTION__,__LINE__,fname);
      exit(1);
    }

    myMap::iterator it = ret->mm.find(chr);
    if(it==ret->mm.end())
      ret->mm[chr] =d ;
    else if(it->second.file==fileno){
      fprintf(stderr,"[persaf::persaf_init] Problem with chromosome %s: key already exists, SAF file needs to be sorted (e.g. sort the file -rf that was used to create the SAF)\n",chr);
      exit(1);
    }else{
      fprintf(stderr,"[persaf::persaf_init] Chromosome %s is in both %s and %s, a chromosome can only be in one of the saf files of '%s' (join the parts with realSFS cat), will exit\n",chr,ret->fnames[it->second.file],fname,ret->fname);
      exit(1);
    }
  }

  fclose(fp);

  char *tmp =(char*)calloc(strlen(fname)+100,sizeof(char));//that should do it
  memcpy(tmp,fname,strlen(fname)-3);

  //  fprintf(stderr,"tmp:%s\n",tmp);

  char *tmp2 = (char*)calloc(strlen(fname)+100,1);
  snprintf(tmp2,strlen(fname)+100,"%sgz",tmp);
  if(verbose)
    fprintf(stderr,"[persaf::persaf_init] Assuming .saf.gz file is %s\n",tmp2);
  BGZF *saf = bgzf_open(tmp2,"r");
  if(!saf){
    fprintf(stderr,"[persaf::persaf_init] Problem opening file \'%s\', will exit.\n",tmp2);
    exit(1);
  }
  my_bgzf_seek(saf,8,SEEK_SET);
  ret->safs.push_back(saf);
  if(ret->version!=safversion(tmp2)){
    fprintf(stderr,"[persaf::persaf_init] Version mismatch between %s and %s (%d and %d)\n",fname,tmp2,ret->version,safversion(tmp2));
    exit(1);
  }

  snprintf(tmp2,strlen(fname)+100,"%spos.gz",tmp);
  if(verbose)
    fprintf(stderr,"[persaf::persaf_init] Assuming .saf.pos.gz file is %s\n",tmp2);
  BGZF *pos = bgzf_open(tmp2,"r");
  if(!pos){
    fprintf(stderr,"[persaf::persaf_init] Problem opening file \'%s\', will exit.\n",tmp2);
    exit(1);
  }
  my_bgzf_seek(pos,8,SEEK_SET);
  ret->poss.push_back(pos);
  if(ret->version!=safversion(tmp2)){
    fprintf(stderr,"[persaf::persaf_init] Version mismatch between %s and %s (%d and %d)\n",fname,tmp2,ret->version,safversion(tmp2));
    exit(1);
  }

  free(tmp);
  free(tmp2);
}

template <typename T>
persaf * persaf_init(char *fname, int verbose)
{
  persaf *ret = new persaf;
  ret->fname = strdup(fname);
  ret->pos = ret->saf = NULL;
  ret->toKeep = NULL;
  ret->ppos = NULL;
  ret->kind = 0;
  ret->dontRead = 0;
  ret->nSites = 0;
  ret->sumBand = 0;
  std::vector<char*> files = saf_filelist(fname);
  for(size_t i=0;i<files.size();i++){
    ret->fnames.push_back(files[i]);//freed by persaf_destroy
    persaf_add(ret,files[i],i,verbose);
  }
  ret->saf = ret->safs[0];
  ret->pos = ret->poss[0];
  if(verbose&&files.size()>1)
    fprintf(stderr,"[persaf::persaf_init] '%s' is %lu saf files with %lu chromosomes and %lu sites in all\n",fname,files.size(),ret->mm.size(),ret->nSites);
  return ret;
}

template persaf* persaf_init<float>(char *fname, int verbose);

//chr start stop is given from commandine
//if chr==NULL, then this function is only called once
myMap::iterator iter_init(persaf *pp, char *chr, int start, int stop)
{
  //  fprintf(stderr,"kind:%d start:%d stop:%d dontread:%d\n",pp->kind,start,stop,pp->dontRead);
  pp->dontRead = 0;
  ASSERT(chr!=NULL);
  myMap::iterator it = pp->mm.find(chr);
  if(it==pp->mm.end()){
    fprintf(stderr,"\t-> [%s] Problem finding chr: %s\n",__FUNCTION__,chr);
    return it;
  }
  persaf_select(pp,it->second);
  my_bgzf_seek(pp->saf,it->second.saf,SEEK_SET);

  if(pp->toKeep==NULL)
    pp->toKeep = keep_alloc<char>();
  pp->at =-1;
  if(start==-1&&stop==-1&&pp->kind==0){
    keep_set<char>(pp->toKeep,it->second.nSites,0);
    memset(pp->toKeep->d,1,it->second.nSites);
    pp->toKeep->first = 0;
    pp->toKeep->last = it->second.nSites;
    return it;
  }

  //   fprintf(stderr,"doing pos: kind:%d nsites:%lu\n\n",pp->kind,it->second.nSites);
  my_bgzf_seek(pp->pos,it->second.pos,SEEK_SET);
  if(pp->ppos){
    delete [] pp->ppos;
  }
  pp->ppos = new int[it->second.nSites];
  my_bgzf_read(pp->pos,pp->ppos,sizeof(int)*it->second.nSites);

  keep_set<char>(pp->toKeep,it->second.nSites,0);
  keep_clear(pp->toKeep);

  size_t first=0;
  if(start!=-1){
    //fprintf(stderr,"ppos[%d]:%d start:%d pp<start:%d\n",first,pp->ppos[first],start,pp->ppos[first]<start);
    while(first<it->second.nSites&&pp->ppos[first]<start){
      // fprintf(stderr,"ppos[%d]:%d\n",first,pp->ppos[first]);
      first++;
    }
  }

  //   fprintf(stderr,"first:%d\n",first);
  size_t last = it->second.nSites;
  if(stop!=-1&&last>0&&stop<=pp->ppos[last-1]){
    last=first;
    while(pp->ppos[last]<stop) 
      last++;
  }
  // fprintf(stderr,"last:%d\n",last);

  for(size_t s=first;s<last;s++)
    keep_set<char>(pp->toKeep,s,1);

  if(pp->kind==0){
    delete [] pp->ppos;
    pp->ppos=NULL;
  }
  return it;
}

template <typename T>
size_t iter_read(persaf *saf, T *&data, T *buffer, int *pos)
{
  ASSERT(buffer);
  
  int band[2];
  
  if(saf->dontRead==1)
    return 0;

  reread: 

  if(saf->toKeep && saf->at >= (int)saf->toKeep->last)
    return 0;

  size_t ret = 0;

  if (saf->version==3)
  {
    ret = bgzf_read(saf->saf, band, 2*sizeof(int));
    if (ret==0)
      return ret;
    ASSERT(ret == 2*sizeof(int));
  }
  else
  {
    band[0] = 0;
    band[1] = saf->nChr+1;
  }
  //check the band before reading it into buffer, which has room for nChr+1 values
  //a band of length 0 would be read as the end of the data (angsd never writes one)
  if(band[0]<0 || band[1]<=0 || band[0]+band[1]>(int)saf->nChr+1){
    fprintf(stderr,"[%s] Problem with %s: band start %d and length %d don't fit in the %lu values of nChr %lu, the saf file is broken\n",__FUNCTION__,saf->fname,band[0],band[1],saf->nChr+1,saf->nChr);
    exit(1);
  }
  //a site that is kept is read straight into data, the others into buffer
  int keepSite = saf->toKeep==NULL || saf->toKeep->d[saf->at+1];
  if(keepSite && (data==NULL || band[1]>data[1])){
    delete [] data;
    data = new float[band[1]+2];
    data[1] = band[1];//its length, also if the read below fails
  }
  T *to = keepSite ? data+2 : buffer;
  //not really sure why this was set conditional of saf->kind
  ret = saf->kind!=1 ? bgzf_read(saf->saf, to, band[1]*sizeof(T)) : band[1];
  if(ret==0)
    return ret;
  ASSERT(ret==band[1]*sizeof(T));

  saf->at++;
  //   fprintf(stdout,"saf->at:%d ret:%d\n",saf->at,ret);
  if(saf->ppos && saf->kind>0)
    *pos = saf->ppos[saf->at];
  //   fprintf(stderr,"[%s] posi:%d\n",__FUNCTION__,*pos);

  if(keepSite)
  {
    data[0] = static_cast<T>(band[0]);
    data[1] = static_cast<T>(band[1]);
    return ret;
  }

  goto reread;
}

template size_t iter_read(persaf *saf, float *&data, float *buffer, int *pos);
