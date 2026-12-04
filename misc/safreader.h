#pragma once
#include <cstring>
#include <cstdlib>
#include <map>
#include <htslib/bgzf.h>
#include "keep.hpp"
#include "header.h"

typedef struct{
  size_t nSites;//sum of all sites
  size_t sumBand;
  size_t nChr;//nr of chromosomes(bins)
  myMap mm;
  BGZF *pos;
  BGZF *saf;
  int version;//safv3 = 2, safv4=3; abit stupid the v doesn follow safv
  keep<char> *toKeep;
  int at;
  int *ppos;
  int kind;//0 = only llh; 1 = only pos ; 2 = both
  char *fname;
  int dontRead;
}persaf;

template <typename T> size_t iter_read(persaf *saf, T *&data, T *buffer, int *pos);
template <typename T> persaf* persaf_init(char *fname, int verbose);
void writesaf_header(FILE *fp, persaf *pp);
void persaf_destroy(persaf *pp);
//decompress the .saf.gz and .saf.pos.gz of pp with nThreads threads (a pool shared by all saf files)
void persaf_set_threads(persaf *pp, int nThreads);
//compress fp, a file open for writing, with the same pool. Close fp before persaf_threads_destroy
void persaf_write_threads(BGZF *fp, const char *fname, int nThreads);
//free the shared pool, call after persaf_destroy of all saf files
void persaf_threads_destroy();
myMap::iterator iter_init(persaf*, char*, int, int);
