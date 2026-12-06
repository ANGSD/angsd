//DRAGON fix degree of freedom in chisq unknown
#include "abc.h"
typedef struct{
  double *freq_EM;
  double *freq_EM_unknown; 
  double *freq_post; 
  double *freq_phat; //counts based freq
  double *lrt_tri; 
  double *lrt_EM; 
  double *lrt_EM_unknown;
  double *freq;//this is simply a copy pointer to one of the above
  double *lrt;//can be a copy of hte two above

}freqStruct;



class abcFreq:public abc{
private:
  int underflowprotect;
  kstring_t bufstr;
  Chisqdist *chisq1;
  Chisqdist *chisq2;
  Chisqdist *chisq3;
  int nInd;
  char *refName;
  char *ancName;
  char *indFname;
  static double EM_start;//static due to called from analysisEstErorr,analysisAsso
  static int emIter;//static due to called from analysisEstErorr,analysisAsso
  double eps;
  
  void prepPrint(funkyPars *pars);

  BGZF *outfileZ;
  BGZF *outfileZ2;

  int doMaf;

  double rmTriallelic;


  //emil
  char *doAsso;
  int ifDoAsso;
  int forceMaf;
  
  int doPost;
  int doSNP;
  int doMajorMinor;
  int GL;

  double minMaf;
  double SNP_pval;
  double SNP_pval_tri;
  int beagleProb;
  int minInd;
  int inputIsBeagle;
  int skipMissing;
  int rmSNPs;
public:
  int algoGeno(double *liks,int major_offset,int minor_offset,int numInds,int underFlowProtect,double *pest,double *postp);
  static double *indF;
  void run(funkyPars  *pars);
  void likeFreq(funkyPars *pars,freqStruct *freq);

  void postFreq(funkyPars *pars,freqStruct *freq);
  void clean(funkyPars *pars);  
  void print(funkyPars *pars);  
  void openfile(const char *outfiles);
  void getOptions(argStruct *arguments);
  void printArg(FILE *argFile);
  abcFreq(const char *outfiles,argStruct *arguments,int inputtype);
  ~abcFreq();
  static double emFrequencyNoFixed_F(double *loglike,int numInds, int iter,double start,int *keep,int keepInd,int major,int posi);
  static double emFrequencyNoFixed(double *loglike,int numInds, int iter,double start,int *keep,int keepInd,int major,int posi);
  static double emFrequencyNoFixed_ext(double *loglike,int numInds,int *keep,int keepInd,int major,int posi);
  static double likeNoFixedMinor(double p,double *logLikes,int numInds,int major);
  static double likeNoFixedMinor_F(double p,double *logLikes,int numInds,int major,double *F);
  static double emFrequency_F(double *loglike,int numInds, int iter,double start,int *keep,int keepInd);
  static double emFrequency(double *loglike,int numInds, int iter,double start,int *keep,int keepInd);
  static double emFrequencyHWE(double *loglike,int numInds, int iter,double start,int *keep,int keepInd);
  static double emFrequency_ext(double *loglike,int numInds,int *keep,int keepInd);
  static double likeFixedMinor(double p,double *logLikes,int numInds);
  static double likeFixedMinor_F(double p,double *logLikes,int numInds,double *F);
  static double isMultiAllelic(double *loglike,int numInds, int iter,double start,int *keep,int keepInd,int major,int posi);
  static double likeMultiAllelic(double *p,double *logLikes,int numInds,int *keep);
};


