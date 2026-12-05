
#include <ctime>
#include <unistd.h>
#include "realSFS_args.h"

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
  p->tole=1e-10;
  p->nThreads=4;
  p->nSites =0;
  p->onlyOnce = 0;
  p->emAccl =1;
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
  if(argc==0)
    return p;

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
    else  if(!strcasecmp(*argv,"-m"))
      p->emAccl = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-emaccl"))
      p->emAccl = atoi(argval(argv));
    else  if(!strcasecmp(*argv,"-seed"))
      p->seed = atol(argval(argv));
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
    }else{
      p->saf.push_back(persaf_init<float>(*argv,1));
      //   fprintf(stderr,"toKeep:%p\n",p->saf[p->saf.size()-1]->toKeep);
    }
    argv++;
  }
  for(int i=0;i<p->saf.size();i++)
    persaf_set_threads(p->saf[i],p->nThreads);
  //-seed 0: new start values and bootstrap samples every run, -seed -1: flat start values and a fixed seed
  if(p->seed==0){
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
  delete p;
}
