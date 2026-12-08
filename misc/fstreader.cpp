
#include "safreader.h"
#include "fstreader.h"

#include "misc.h"



//the magic value of the .fst.idx (raw) and the .fst.gz (after decompression)
static int magic_ok(const char *buf){
  return 0==memcmp(buf,"fstv1",6);
}

//checks the magic value of the .fst.gz file
void fstversion(const char *fname){
  gzFile gz=Z_NULL;
  gz = gzopen(fname,"r");
  if(gz==Z_NULL){
    fprintf(stderr,"\t-> Problem opening file: \'%s\'\n",fname);
    exit(1);
  }
  char buf[8];
  int n=gzread(gz,buf,8*sizeof(char));
  gzclose(gz);
  if(n!=8||!magic_ok(buf)){
    fprintf(stderr,"\t-> \'%s\' is not an fst file from realSFS fst index\n",fname);
    exit(1);
  }
}


void destroy(myFstMap &mm){
  for(myFstMap::iterator it=mm.begin();it!=mm.end();++it)
    free(it->first);
  mm.clear();
}


void perfst_destroy(perfst *pp){
  bgzf_close(pp->fp);
  destroy(pp->mm);
  for(int i=0;i<pp->names.size();i++)
    free(pp->names[i]);
  delete pp;
}



void writefst_header(FILE *fp,perfst *pp){
  fprintf(fp,"\t-> Information from index file: nSites:%lu nChrs:%lu\n",pp->nSites,pp->mm.size());
  for(int i=0;i<pp->names.size();i++)
    fprintf(fp,"\t-> Population[%d]: %s\n",i,pp->names[i]);
  int i=0;
  for(myFstMap::const_iterator it=pp->mm.begin();it!=pp->mm.end();++it){
    dat d = it->second;
    fprintf(fp,"\t\t%d\t%s\t%zu\t%ld\n",i++,it->first,d.nSites,(long int)d.off);
  }

}


static void fst_problem(const char *fname,const char *what){
  fprintf(stderr,"\t-> Problem reading %s from \'%s\', the fst index file is broken\n",what,fname);
  exit(1);
}

perfst * perfst_init(char *fname){
  if(fname==NULL){
    fprintf(stderr,"\t-> Must supply an fst index file (.fst.idx)\n");
    exit(1);
  }
  size_t flen=strlen(fname);
  if(flen<3||strcmp(fname+flen-3,"idx")!=0){
    fprintf(stderr,"\t-> \'%s\' is not an fst index file, give the .fst.idx file\n",fname);
    exit(1);
  }
  FILE *fp = NULL;
  fp=fopen(fname,"r");
  if(fp==NULL){
    fprintf(stderr,"\t-> Problem opening file: \'%s\'\n",fname);
    exit(1);
  }
  //the magic value must be checked on the raw bytes, the .fst.gz also starts with fstv1 after decompression
  char buf[8];
  if(fread(buf,1,8,fp)!=8||!magic_ok(buf)){
    fprintf(stderr,"\t-> \'%s\' is not an fst index file from realSFS fst index, give the .fst.idx file\n",fname);
    exit(1);
  }
  perfst *ret = new perfst ;
  ret->nSites =0;
  ret->version=0;
  //read names
  size_t nit=0;
  if(fread(&nit,sizeof(size_t),1,fp)!=1||nit<2||nit>1000)
    fst_problem(fname,"the number of populations");
  for(size_t i=0;i<nit;i++){
    size_t clen;
    if(fread(&clen,sizeof(size_t),1,fp)!=1||clen>1000000)
      fst_problem(fname,"the population names");
    char *nam =(char*) calloc(clen+1,1);
    if(fread(nam,sizeof(char),clen,fp)!=clen)
      fst_problem(fname,"the population names");
    ret->names.push_back(nam);
  }
  size_t clen;
  size_t nread;
  while((nread=fread(&clen,1,sizeof(size_t),fp))>0){
    if(nread!=sizeof(size_t)||clen>1000000)
      fst_problem(fname,"a chromosome name");
    char *chr = (char*)calloc(clen+1,1);
    if(fread(chr,1,clen,fp)!=clen)
      fst_problem(fname,"a chromosome name");
    dat d;
    if(1!=fread(&d.nSites,sizeof(size_t),1,fp))
      fst_problem(fname,"the number of sites");
    ret->nSites += d.nSites;
    if(1!=fread(&d.off,sizeof(int64_t),1,fp))
      fst_problem(fname,"an offset");
    myFstMap::iterator it = ret->mm.find(chr);
    if(it==ret->mm.end())
      ret->mm[chr] =d ;
    else{
      fprintf(stderr,"\t-> Problem with chr: %s, it is in \'%s\' twice\n",chr,fname);
      exit(1);
    }  
  }
  fclose(fp);
  //the .fst.gz is the name with idx replaced by gz
  char *tmp2 = (char*)calloc(flen+1,1);
  memcpy(tmp2,fname,flen-3);
  strcat(tmp2,"gz");
  fprintf(stderr,"\t-> Assuming .fst.gz file: %s\n",tmp2);
  fstversion(tmp2);
  ret->fp = bgzf_open(tmp2,"r");
  if(ret->fp==NULL){
    fprintf(stderr,"\t-> Problem opening file: \'%s\'\n",tmp2);
    exit(1);
  }
  my_bgzf_seek(ret->fp,8,SEEK_SET);

  free(tmp2);
  //  writefst_header(stderr,ret);
  return ret;
 }
