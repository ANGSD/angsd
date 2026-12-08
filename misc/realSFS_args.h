#pragma once
#include "../prep_sites.h"
#include "safreader.h"
#include <vector>

typedef struct {
  int verbose;
  char *chooseChr;
  int start;
  int stop;
  size_t nSites;
  int maxIter;
  double tole;
  int nThreads;
  std::vector<char *> sfsfname;
  std::vector<persaf *> saf;
  //  char *fname;
  int onlyOnce;
  int emAccl;//0 regular EM, 1 accelerated EM, 2 window EM
  int nBlocks;//window EM: the sites are split into this many blocks
  int winSize;//window EM: the sfs is the mean of the estimates from the last winSize blocks
  int maxEpochs;//window EM: maximum number of passes over the data
  int polish;//window EM: then at most this many iterations of the accelerated EM on all sites
  char *outname;
  int win;
  int step;
  int type;
  int oldout;
  long seed;//<-seed=-1 flat start values and a fixed seed;seed=0 means time; othervise it will be used as seed
  int bootstrap;
  int resample_chr;//nspope; 1=bootstrap sites by resampling chromosomes, 0=regular bootstrap
  filt *fl;
  int whichFst;
  int fold;
  int remapping;
  char *ref;
  char *anc;
  int banded;
}args;
args * getArgs(int argc,char **argv);
void destroy_args(args *p);
