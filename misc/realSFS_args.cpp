
#include <ctime>
#include <unistd.h>
#include "realSFS_args.h"
#include "realSFS_shuffle.h"

//the value after an option, exits if there is none
static char *argval(char **&argv){
  if(argv[1]==NULL){
    fprintf(stderr,"\t-> Option %s needs a value\n",argv[0]);
    exit(1);
  }
  return *(++argv);
}

args * getArgs(int argc,char **argv){
  args *p = new args;
  p->verbose =0;
  p->bootstrap = 0;
  p->resample_chr = 0;
  p->chooseChr=NULL;
  p->start=p->stop=-1;
  p->maxIter=1e2;
  p->tole=-1;//set below, the default depends on the EM
  p->nThreads=4;
  p->nSites =0;
  p->onlyOnce = 0;
  p->emAccl =1;
  p->nBlocks = 500;
  p->winBlocks = -1;//nBlocks/5
  p->outname = NULL;
  p->start=p->stop=-1;
  p->win=p->step=-1;
  p->type =0;
  p->oldout =0;
  p->seed = 0;
  p->fl = NULL;
  p->whichFst = 0;
  p->fold=0;
  p->remapping=0;
  p->ref=p->anc=NULL;
  p->banded=0;
  if(argc==0){
    p->tole = 1e-10;
    return p;
  }
  std::vector<char *> fnames;//the saf files, opened after the options
  int nblocksGiven = 0,seedGiven = 0;

  while(*argv){
    //    fprintf(stderr,"%s\n",*argv);
    if(!strcasecmp(*argv,"-tole"))
      p->tole = atof(argval(argv));
    else  if(!strcasecmp(*argv,"-P"))
      p->nThreads = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-cores"))
      p->nThreads = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-v"))
       p->verbose = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-win"))
      p->win = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-type"))
      p->type = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-fold"))
      p->fold = atoi(argval(argv));  
    else  if(!strcasecmp(*argv,"-remapping"))
      p->remapping = atoi(argval(argv));  
    else  if(!strcasecmp(*argv,"-ref"))
      p->ref = strdup(argval(argv));  
    else  if(!strcasecmp(*argv,"-anc"))
      p->anc = strdup(argval(argv));  
    else  if(!strcasecmp(*argv,"-step"))
      p->step = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-bootstrap"))
      p->bootstrap = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-resample_chr"))
      p->resample_chr = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-banded"))
      p->banded = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-maxiter"))
      p->maxIter = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-niter"))
      p->maxIter = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-oldout"))
      p->oldout = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-nsites"))
      p->nSites = atol(argval(argv));
    else  if(!strcasecmp(*argv,"-block"))
      p->nSites = atol(argval(argv));
    else  if(!strcasecmp(*argv,"-m")||!strcasecmp(*argv,"-emaccl")){
      char *opt = *argv;
      char *val = argval(argv);
      char *end = NULL;
      long m = strtol(val,&end,10);
      if(*val=='\0'||*end!='\0'||m<0||m>2){
        fprintf(stderr,"\t-> %s must be 0 (regular EM), 1 (accelerated EM) or 2 (window EM), not \'%s\'\n",opt,val);
        exit(1);
      }
      p->emAccl = m;
    }
    else  if(!strcasecmp(*argv,"-em")){
      char *val = argval(argv);
      if(!strcasecmp(val,"em"))
        p->emAccl = 0;
      else if(!strcasecmp(val,"accel"))
        p->emAccl = 1;
      else if(!strcasecmp(val,"window"))
        p->emAccl = 2;
      else{
        fprintf(stderr,"\t-> -em must be em, accel or window, not \'%s\'\n",val);
        exit(1);
      }
    }
    else  if(!strcasecmp(*argv,"-nblocks")){
      p->nBlocks = atoi(argval(argv));
      nblocksGiven = 1;
    }
    else  if(!strcasecmp(*argv,"-winblocks"))
      p->winBlocks = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-seed")){
      p->seed = atol(argval(argv));
      seedGiven = 1;
    }
    else  if(!strcasecmp(*argv,"-onlyonce"))
      p->onlyOnce = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-r")){
      p->chooseChr = get_region(argval(argv),p->start,p->stop);
    }
    else  if(!strcasecmp(*argv,"-whichFst"))
      p->whichFst = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-sfs")){
      p->sfsfname.push_back(strdup(argval(argv)));
    }
    else  if((!strcasecmp(*argv,"-fstout"))||(!strcasecmp(*argv,"-outname"))){
      p->outname = strdup(argval(argv));
    }else  if(!strcasecmp(*argv,"-sites")){
      p->fl = filt_read(argval(argv));
    }
    else if((*argv)[0]=='-'){
      fprintf(stderr,"\t-> Unknown option: \'%s\'\n",*argv);
      exit(1);
    }else
      fnames.push_back(*argv);
    argv++;
  }
  //a list of the blocks of realSFS shuffle is used by window EM, which reads one block at a time.
  //saf has block 0 of each population, for its nChr
  size_t nLists = 0;
  for(size_t i=0;i<fnames.size();i++){
    shuffle_list l;
    nLists += shuffle_list_read(fnames[i],l);
  }
  if(nLists>0&&nLists<fnames.size()){
    fprintf(stderr,"\t-> The lists of the blocks of realSFS shuffle can't be used with other saf files\n");
    exit(1);
  }
  for(size_t i=0;i<fnames.size();i++){
    shuffle_list l;
    if(!shuffle_list_read(fnames[i],l)){
      p->saf.push_back(persaf_init<float>(fnames[i],1));
      continue;
    }
    if(p->emAccl!=2){
      fprintf(stderr,"\t-> '%s' is a list of the blocks of realSFS shuffle, they can only be used with -em window\n",fnames[i]);
      exit(1);
    }
    shuffle_list first;
    if(i>0&&p->shuffled.size()>0)
      shuffle_list_read(p->shuffled[0],first);
    if(l.pop!=(int)i||l.nPop!=(int)fnames.size()||(i>0&&(p->shuffled.size()==0||l.nBlocks!=first.nBlocks||l.seed!=first.seed||l.files.size()!=first.files.size()))){
      fprintf(stderr,"\t-> The populations must be the lists of one run of realSFS shuffle in their order, '%s' is population %d of %d (-nblocks %d -seed %ld)\n",fnames[i],l.pop,l.nPop,l.nBlocks,l.seed);
      exit(1);
    }
    if(nblocksGiven||seedGiven||p->chooseChr||p->fl||p->nSites||p->bootstrap){
      fprintf(stderr,"\t-> -nblocks, -seed, -r, -sites, -nsites and -bootstrap can't be used with the blocks of realSFS shuffle, they were made with -nblocks %d -seed %ld\n",l.nBlocks,l.seed);
      exit(1);
    }
    p->nBlocks = l.nBlocks;
    p->seed = l.seed;
    p->shuffled.push_back(strdup(fnames[i]));
    p->saf.push_back(persaf_init<float>((char*)l.files[0].c_str(),1));
  }
  for(int i=0;i<p->saf.size();i++)
    persaf_set_threads(p->saf[i],p->nThreads);
  //window EM compares the log likelihood per site between epochs, 2e-7 is the same as the
  //default of winsfs (1e-4 for the sum over 500 blocks of the log likelihood per site)
  if(p->tole<0)
    p->tole = p->emAccl==2?2e-7:1e-10;
  if(p->emAccl==2){
    if(p->nBlocks<1||p->nBlocks>65535||p->maxIter<1||(p->winBlocks!=-1&&p->winBlocks<1)){
      fprintf(stderr,"\t-> -nblocks must be from 1 to 65535, and -winblocks and -maxiter at least 1 for window EM\n");
      exit(1);
    }
    if(p->winBlocks==-1)
      p->winBlocks = p->nBlocks/5>0?p->nBlocks/5:1;
    if(p->winBlocks>p->nBlocks){
      fprintf(stderr,"\t-> -winblocks (%d) can't be larger than -nblocks (%d)\n",p->winBlocks,p->nBlocks);
      exit(1);
    }
    if(p->nSites)
      fprintf(stderr,"\t-> Warning: with -nsites window EM is done for each block of -nsites sites, not for all sites\n");
    fprintf(stderr,"\t-> Window EM: blocks:%d window:%d epochs(-maxiter):%d tole(per site):%e\n",p->nBlocks,p->winBlocks,p->maxIter,p->tole);
  }
  //-seed 0: new start values and bootstrap samples every run, -seed -1: flat start values and a fixed seed
  if(p->seed==0&&p->shuffled.size()==0){
    p->seed = time(NULL)^((long)getpid()<<16);
    fprintf(stderr,"\t-> Using %ld as seed, use -seed %ld to get the same result again\n",p->seed,p->seed);
  }
  if(p->seed==-1&&p->bootstrap)
    fprintf(stderr,"\t-> -seed -1 uses the same seed every run, so every run gives the same bootstrap replicates. Use -seed 0 or a different seed for each run\n");
  srand48(p->seed);
  for(int i=0;(p->saf.size()>1||p->fl!=NULL)&&(i<p->saf.size());i++)
    p->saf[i]->kind =2;
  fprintf(stderr,"\t-> args: tole:%f nthreads:%d maxiter:%d nsites(block):%lu start:%s chr:%s start:%d stop:%d fstout:%s oldout:%d seed:%ld bootstrap:%d resample_chr:%d whichFst:%d fold:%d ref:%s anc:%s\n",p->tole,p->nThreads,p->maxIter,p->nSites,p->sfsfname.size()!=0?p->sfsfname[0]:NULL,p->chooseChr,p->start,p->stop,p->outname,p->oldout,p->seed,p->bootstrap,p->resample_chr,p->whichFst,p->fold,p->ref,p->anc);

  if((p->win==-1 &&p->step!=-1) || (p->win!=-1&&p->step==-1)){
    fprintf(stderr,"\t-> Both -win and -step must be supplied for sliding window analysis\n");
    exit(1);

  }
  if(!p->bootstrap&&p->resample_chr){//nspope; can't resample without setting bootstrap reps
    fprintf(stderr,"\t-> Cannot use -resample_chr if number of bootstrap reps is not set with -bootstrap\n");
    exit(1);
  }
  if(p->resample_chr&&p->nSites){//the blocks of -nSites can start and end inside a chromosome
    fprintf(stderr,"\t-> Cannot use -resample_chr with -nSites\n");
    exit(1);
  }
  if(p->chooseChr){
    if(p->resample_chr){//nspope; doesn't make sense to resample by chromosome when region specified
      fprintf(stderr,"\t-> Cannot use -resample_chr if region is specified with -r\n");
      exit(1);
    }
    for(int i=0;i<p->saf.size();i++)
      if(p->saf[i]->mm.find(p->chooseChr)==p->saf[i]->mm.end()){
	fprintf(stderr,"\t-> Problem finding chromosome: \'%s\' in saffile:%s\n",p->chooseChr,p->saf[i]->fname);
	exit(1);
      }
  }
  return p;
}


void destroy_safvec(std::vector<persaf *> &saf){
  //fprintf(stderr,"destroy &saf\n");
  for(int i=0;i<saf.size();i++)
    persaf_destroy(saf[i]);
  persaf_threads_destroy();
}


void destroy_args(args *p){
  //  fprintf(stderr,"destroy args\n");
  destroy_safvec(p->saf);
  if(p->outname)
    free(p->outname);
  for(int i=0;i<p->sfsfname.size();i++)
    free(p->sfsfname[i]);
  for(size_t i=0;i<p->shuffled.size();i++)
    free(p->shuffled[i]);
  delete p;
}
