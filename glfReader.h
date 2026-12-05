#pragma once
#include <htslib/bgzf.h>
#include "argStruct.h"
#include "analysisFunction.h"

//binary glf: per site nInd*nGL doubles, no positions (sites are numbered from 0 on the first reference)
//The file can be bgzf (as written by msToGlf), gzip or uncompressed. A bgzf file is decompressed
//with -P threads.
class glfReader{
private:
  int nInd;
  BGZF *fp;
  int nGL;//10 for -glf, 3 for -glf3
  int pos;//position of the next site
  int threadsSet;//threads are added at the first fetch, -P is parsed after the reader is made
public:
  funkyPars *fetch(int chunkSize);
  glfReader(int &nInd_a,const char *fname,int nGL_a);
  ~glfReader();
};
