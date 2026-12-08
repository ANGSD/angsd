#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <unistd.h>
#include <set>
#include <vector>
#include <htslib/bgzf.h>
#include <htslib/kstring.h>

#include "safcat.h"
#include "header.h"
#include "misc.h"

//the output files, removed by text2saf_problem so an error doesn't leave a half written saf
static char *t2s_outnames = NULL;
static BGZF *t2s_saf = NULL;
static BGZF *t2s_safpos = NULL;
static FILE *t2s_safidx = NULL;

static void text2saf_problem(int atline,const char *msg){
  if(atline>0)
    fprintf(stderr,"\t-> Problem with text2saf input at line %d: %s\n",atline,msg);
  else
    fprintf(stderr,"\t-> Problem with text2saf: %s\n",msg);
  if(t2s_outnames){
    if(t2s_saf) bgzf_close(t2s_saf);
    if(t2s_safpos) bgzf_close(t2s_safpos);
    if(t2s_safidx) fclose(t2s_safidx);
    const char *ext[3] = {SAF,SAFPOS,SAFIDX};
    for(int i=0;i<3;i++){
      char *fname = (char*) malloc(strlen(t2s_outnames)+strlen(ext[i])+1);
      strcpy(fname,t2s_outnames);
      strcat(fname,ext[i]);
      unlink(fname);
      free(fname);
    }
  }
  exit(1);
}

//write the index entry and positions of the chromosome that is done
static void text2saf_writechr(const char *chr,std::vector<int> &pos,size_t sumband,int64_t *offs){
  size_t clen = strlen(chr);
  fwrite(&clen,sizeof(size_t),1,t2s_safidx);
  fwrite(chr,1,clen,t2s_safidx);
  size_t NSITES = pos.size();
  fwrite(&NSITES,sizeof(size_t),1,t2s_safidx);
  fwrite(&sumband,sizeof(size_t),1,t2s_safidx);
  fwrite(offs,sizeof(int64_t),2,t2s_safidx);
  my_bgzf_write(t2s_safpos, pos.data(), sizeof(int)*pos.size());
  ASSERT(0==bgzf_flush(t2s_saf));
  ASSERT(0==bgzf_flush(t2s_safpos));
  offs[0] = bgzf_tell(t2s_safpos);
  offs[1] = bgzf_tell(t2s_saf);
}

int main_text2safv4(int argc,char **argv){
  fprintf(stderr,"\t-> This will convert a text saf file into a safv4 file\n");
  fprintf(stderr,"\t-> Each line is: chr pos (1-based) [start length] values, with start and length only for -isbanded 1\n");
  fprintf(stderr,"\t-> With -isbanded 0 there are nChr+1 values on each line, like the output of 'realSFS print'\n");
  fprintf(stderr,"\t Examples:\n\t\t \'realSFS text2saf file.txt -outnames converted -nchr 20 -isbanded 0 -P 10\'\n");
  fprintf(stderr,"\t\t Possible options: -outnames PREFIX -nchr INT -isbanded [0/1] -P nThreads \n");
  char *outnames = NULL;
  char *infile = NULL;
  int nThreads = 1;
  int nchr = 0;
  int isbanded = -1;
  while(*argv){
    if(!strcasecmp(*argv,"-outnames")||!strcasecmp(*argv,"-nchr")||!strcasecmp(*argv,"-isbanded")||!strcasecmp(*argv,"-P")){
      if(argv[1]==NULL){
	fprintf(stderr,"\t-> %s needs a value\n",*argv);
	exit(1);
      }
    }
    if(!strcasecmp(*argv,"-outnames"))
      outnames = strdup(*(++argv));
    else if(!strcasecmp(*argv,"-nchr"))
      nchr = atoi(*(++argv));
    else if(!strcasecmp(*argv,"-isbanded"))
      isbanded = atoi(*(++argv));
    else if(!strcasecmp(*argv,"-P"))
      nThreads = atoi(*(++argv));
    else if(infile==NULL)
      infile = strdup(*argv);
    else{
      fprintf(stderr,"\t-> Unknown argument or more than one input file: %s\n",*argv);
      exit(1);
    }
    argv++;
  }
  if(infile==NULL || outnames==NULL || nchr<=0 || (isbanded!=0&&isbanded!=1)){
    fprintf(stderr,"\t-> You need to supply an input file, -outnames PREFIX -nchr INT (>0) -isbanded [0/1]\n");
    exit(1);
  }
  fprintf(stderr,"\t-> outnames: \'%s\' infile: %s nThreads: %d nchr: %d isbanded: %d\n",outnames,infile,nThreads,nchr,isbanded);

  BGZF *infilefp = bgzf_open(infile,"rb");
  if(infilefp==NULL){
    fprintf(stderr,"\t-> Problem opening input file: %s\n",infile);
    exit(1);
  }

  t2s_outnames = outnames;
  t2s_saf = openFileBG(outnames,SAF);
  t2s_safpos = openFileBG(outnames,SAFPOS);
  t2s_safidx = openFile(outnames,SAFIDX);
  if(t2s_saf==NULL||t2s_safpos==NULL||t2s_safidx==NULL)
    text2saf_problem(0,"can't open the output files");
  fprintf(stderr,"\t-> Number of threads: %d\n",nThreads);
  if(nThreads>1){
    fprintf(stderr,"\t-> Setting threads to: %d for both .saf.gz and saf.pos.gz\n",nThreads);
    bgzf_mt(t2s_saf,nThreads,256);
    bgzf_mt(t2s_safpos,nThreads,256);
  }
  char buf[8]="safv4";
  my_bgzf_write(t2s_saf,buf,8);
  my_bgzf_write(t2s_safpos,buf,8);
  fwrite(buf,1,8,t2s_safidx);
  size_t snchr = nchr;
  fwrite(&snchr,sizeof(size_t),1,t2s_safidx);
  int64_t offs[2];
  ASSERT(0==bgzf_flush(t2s_safpos));ASSERT(0==bgzf_flush(t2s_saf));
  offs[0] = bgzf_tell(t2s_safpos);
  offs[1] = bgzf_tell(t2s_saf);

  kstring_t kstr = {0,0,NULL};
  const char *delims = "\t\n\r ";
  char msg[1024];
  char *chr = NULL;
  std::set<char*,ltstr> donechrs;//chromosomes already written, they must not come again
  std::vector<int> pos;
  size_t sumband = 0;
  int atline = 0;
  float *flt = new float[nchr+1];
  while(bgzf_getline(infilefp,'\n',&kstr)>=0){
    atline++;
    char *tmpChr = strtok(kstr.s,delims);
    if(tmpChr==NULL)//empty line
      continue;
    if(chr!=NULL&&strcmp(tmpChr,chr)!=0){
      //switch chr
      text2saf_writechr(chr,pos,sumband,offs);
      donechrs.insert(chr);
      chr = NULL;
      sumband = 0;
      pos.clear();
    }
    if(chr==NULL){
      if(donechrs.count(tmpChr)){
	snprintf(msg,1024,"chromosome \'%s\' comes again after other chromosomes, the lines of a chromosome must be together",tmpChr);
	text2saf_problem(atline,msg);
      }
      chr = strdup(tmpChr);
    }
    char *tok = strtok(NULL,delims);
    if(tok==NULL)
      text2saf_problem(atline,"no position");
    int tmppos = atoi(tok)-1;
    if(tmppos<0){
      snprintf(msg,1024,"position \'%s\' is not 1 or more",tok);
      text2saf_problem(atline,msg);
    }
    if(pos.size()>0&&tmppos<=pos[pos.size()-1]){
      snprintf(msg,1024,"position %d is not after the previous position %d, the input must be sorted",tmppos+1,pos[pos.size()-1]+1);
      text2saf_problem(atline,msg);
    }
    pos.push_back(tmppos);

    int bin_len[2] = {0,nchr+1};
    if(isbanded){
      for(int i=0;i<2;i++){
	if((tok=strtok(NULL,delims))==NULL)
	  text2saf_problem(atline,"no band start and length (-isbanded 1)");
	bin_len[i] = atoi(tok);
      }
      if(bin_len[1]==0)
	text2saf_problem(atline,"a band of length 0, a site must have at least one value");
      if(bin_len[0]<0||bin_len[1]<0||bin_len[0]+bin_len[1]>nchr+1){
	snprintf(msg,1024,"band start %d and length %d don't fit in the %d values of -nchr %d",bin_len[0],bin_len[1],nchr+1,nchr);
	text2saf_problem(atline,msg);
      }
    }
    for(int i=0;i<bin_len[1];i++){
      if((tok=strtok(NULL,delims))==NULL){
	snprintf(msg,1024,"%d values, expected %d",i,bin_len[1]);
	text2saf_problem(atline,msg);
      }
      flt[i] = atof(tok);
    }
    if(strtok(NULL,delims)!=NULL){
      snprintf(msg,1024,"more than %d values, check -nchr and -isbanded",bin_len[1]);
      text2saf_problem(atline,msg);
    }
    sumband += bin_len[1];
    my_bgzf_write(t2s_saf, bin_len, sizeof(int)*2);
    my_bgzf_write(t2s_saf, flt, sizeof(float)*bin_len[1]);
  }
  if(chr!=NULL){
    text2saf_writechr(chr,pos,sumband,offs);
    donechrs.insert(chr);
  }

  for(std::set<char*,ltstr>::iterator it=donechrs.begin();it!=donechrs.end();++it)
    free(*it);
  delete [] flt;
  free(kstr.s);
  bgzf_close(infilefp);
  bgzf_close(t2s_saf);
  bgzf_close(t2s_safpos);
  fclose(t2s_safidx);
  free(outnames);
  free(infile);
  return 0;
}
