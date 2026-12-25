#include <pthread.h>
#include <algorithm>
#include <numeric>
#include <ctime>
#include "realSFS_args.h"
#include "realSFS_optim.h"
extern int howOften;
#include "multisafreader.hpp"
#include "misc.h"
#include "safstat.h"
void readSFS(const char *fname, size_t hint, double *ret);

size_t * foldremapper = NULL;
int * foldfactors = NULL;
int * foldkeep = NULL;

template<typename T>
struct emPars
{
  int threadId;
  std::vector <Matrix<T> *> gls;
  size_t from;
  size_t to;
  double lik;
  double *sfs;//shared for all threads
  double *post;//allocated for every thread
  double *inner;//allocated for every thread
  int dim;
};

pthread_t *thd = NULL;
size_t *bootstrap = NULL;
size_t bootnSites = 0;//nspope; number of sites changes if bootstrapping chromosomes
emPars<float> *emp = NULL;

double ttol = 1e-16; 
int nEmIter = 0;//number of whole em iterations, the sfs is from the last one when interrupted
const char *emIterName = "EM iteration";//what nEmIter counts, for the message when interrupted
//wall clock in seconds, for the times written to stderr
static double wallTime(){
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC,&t);
  return t.tv_sec+1e-9*t.tv_nsec;
}
int fast1d = 0;//1: one population and no folding, emStep and lik use the simple loops below
int fast2d = 0;//1: two populations and no folding, emStep and lik use the simple loops below
int emStepLik = 0;//1: emStep also sums the log likelihood of the sites into emPars.lik (window EM)

bool multi_saf_loop (int *bin, int *nchr, int i);

// use a recursive nested loop so we don't need to rewrite this for each # of populations
template <typename T>
double lik(double *sfs, std::vector< Matrix<T> *> &gls, size_t from, size_t to)
{
  ASSERT(from >= 0 && to >=0);
  double r = 0;
  if(fast1d){
    //the same sums in the same order as below, without the index and fold arithmetic
    for (size_t s = from; SIG_COND && s < to; ++s){
      T *row = gls[0]->mat[!bootstrap ? s : bootstrap[s]];
      int stt = row[0];
      int len = row[1];
      const double *pre = sfs+stt;
      double tmp = 0;
      for(int i=0;i<len;i++)
        tmp += pre[i]*row[2+i];
      r += log(tmp);
    }
    return r;
  }
  if(fast2d){
    //the values of a site are the rectangle [stt0,stt0+len0) x [stt1,stt1+len1) of the sfs, a
    //row of it is a run of the sfs. The same products and sums in the same order as below
    size_t stride0 = gls[1]->y;
    for (size_t s = from; SIG_COND && s < to; ++s){
      size_t ss = !bootstrap ? s : bootstrap[s];
      const T *r0 = gls[0]->mat[ss];
      const T *r1 = gls[1]->mat[ss];
      int stt0 = r0[0], len0 = r0[1];
      int stt1 = r1[0], len1 = r1[1];
      const T *g0 = r0+2, *g1 = r1+2;
      double tmp = 0;
      for(int i=0;i<len0;i++){
        const double *pre = sfs+(stt0+i)*stride0+stt1;
        double a = g0[i];
        for(int j=0;j<len1;j++)
          tmp += pre[j]*a*g1[j];
      }
      r += log(tmp);
    }
    return r;
  }
  size_t ss, lind;

  int chr[gls.size()];
  int bin[gls.size()];
  int stt[gls.size()];
  int len[gls.size()];

  for (int p = 0; p<gls.size(); ++p)
    chr[p] = gls[p]->y-1;
  //the distance in the sfs between two values when the bin of population p goes up by 1
  size_t stride[gls.size()];
  stride[gls.size()-1] = 1;
  for (int p = gls.size()-2; p>=0; --p)
    stride[p] = stride[p+1]*(chr[p+1]+1);
  for (size_t s = from; SIG_COND && s < to; ++s)
  {
    ss = !bootstrap ? s : bootstrap[s];

    for (int p = 0; p<gls.size(); ++p)
    {
      bin[p] = 0;
      stt[p] = gls[p]->mat[ss][0];
      len[p] = gls[p]->mat[ss][1]-1;
    }

    double tmp = 0;
    do 
    {
      lind = 0;
      for (int p = 0; p<gls.size(); ++p)
	lind += (stt[p] + bin[p])*stride[p];
      double tmp2 = sfs[foldremapper[lind]] * foldfactors[lind];
      for (int p=0; p<gls.size(); ++p)
	tmp2 *= gls[p]->mat[ss][2 + bin[p]];
      tmp += tmp2;
    }
    while(multi_saf_loop(bin, len, gls.size()-1));

    r += log(tmp);
  }
  return r;
}

// use a recursive nested loop so we don't need to rewrite this for each # of populations
// inner is 0 on entry and on return. A site with narrow bands only touches a
// few values of the sfs, so only those are normalized and added to post. They
// are summed in increasing index order, which gives the same result as
// normalizing all of inner (adding the zeros changes nothing). A site with wide
// bands uses all of inner, which is faster when it touches most of it
template <typename T>
void emStep(double *pre, std::vector<Matrix<T> *> &gls, double *post, size_t start, size_t stop, int dim, double *inner, double *loglik=NULL)
{
  for(int x=0; x<dim; x++)
    post[x] = 0.0;
  if(fast1d){
    //one population and no folding: the values of a site are one band [stt,stt+len) of the sfs.
    //The same products and sums in the same order as the general code below, so the same result
    //The log likelihood is summed in a local variable: loglik points into emp, which the other
    //threads write next to, and writing it for every site was slow. inner is only read where it
    //was just written, so it is not set back to 0
    double ll = 0;
    for(size_t s=start; SIG_COND && s<stop; s++){
      const T *row = gls[0]->mat[!bootstrap ? s : bootstrap[s]];
      int stt = row[0];
      int len = row[1];
      const double *p = pre+stt;
      const T *g = row+2;
      double sum = 0;
      for(int i=0;i<len;i++){
        double v = p[i]*g[i];
        inner[i] = v;
        sum += v;
      }
      ll += log(sum);
      double *q = post+stt;
      for(int i=0;i<len;i++)
        q[i] += inner[i]/sum;
    }
    if(loglik)
      *loglik += ll;
    return;
  }
  if(fast2d){
    //two populations and no folding: the values of a site are the rectangle
    //[stt0,stt0+len0) x [stt1,stt1+len1) of the sfs, and a row of it is a run of the sfs. The
    //same products and sums in the same order as the general code below (it sums the values in
    //increasing index order, row by row), so the same result. inner holds the rectangle
    size_t stride0 = gls[1]->y;
    double ll = 0;
    for(size_t s=start; SIG_COND && s<stop; s++){
      size_t ss = !bootstrap ? s : bootstrap[s];
      const T *r0 = gls[0]->mat[ss];
      const T *r1 = gls[1]->mat[ss];
      int stt0 = r0[0], len0 = r0[1];
      int stt1 = r1[0], len1 = r1[1];
      const T *g0 = r0+2, *g1 = r1+2;
      double sum = 0;
      for(int i=0;i<len0;i++){
        const double *p = pre+(stt0+i)*stride0+stt1;
        double a = g0[i];
        double *q = inner+i*len1;
        for(int j=0;j<len1;j++){
          double v = p[j]*a*g1[j];
          q[j] = v;
          sum += v;
        }
      }
      ll += log(sum);
      for(int i=0;i<len0;i++){
        double *o = post+(stt0+i)*stride0+stt1;
        const double *q = inner+i*len1;
        for(int j=0;j<len1;j++)
          o[j] += q[j]/sum;
      }
    }
    if(loglik)
      *loglik += ll;
    return;
  }
  size_t ss, lind;
   
  int chr[gls.size()];
  int bin[gls.size()];
  int stt[gls.size()];
  int len[gls.size()];
  std::vector<size_t> touched;
  std::vector<char> seen(dim, 0);

  for (int p = 0; p<gls.size(); ++p)
    chr[p] = gls[p]->y-1;
  //the distance in the sfs between two values when the bin of population p goes up by 1
  size_t stride[gls.size()];
  stride[gls.size()-1] = 1;
  for (int p = gls.size()-2; p>=0; --p)
    stride[p] = stride[p+1]*(chr[p+1]+1);

  double ll = 0;//summed here and not in *loglik, see above
  for(size_t s=start; SIG_COND && s<stop; s++)
  {
    ss = !bootstrap ? s : bootstrap[s];

    for (int i = 0; i<gls.size(); ++i)
    {
      bin[i] = 0;
      stt[i] = gls[i]->mat[ss][0];
      len[i] = gls[i]->mat[ss][1] - 1;
    }

    size_t ncomb = 1;
    for (int i = 0; i<gls.size(); ++i)
      ncomb *= len[i]+1;
    bool all = 2*ncomb >= dim;
    touched.clear();
    bool sorted = true;
    do {
      lind = 0;
      for (int p = 0; p<gls.size(); ++p)
	lind += (stt[p] + bin[p])*stride[p];

      size_t to = foldremapper[lind];
      double tmp2 = pre[to] * foldfactors[lind];
      for (int i=0; i<gls.size(); ++i)
        tmp2 *= gls[i]->mat[ss][2 + bin[i]];
      inner[to] += tmp2;
      if(!all && !seen[to]){
	seen[to] = 1;
	if(!touched.empty() && to<touched.back())
	  sorted = false;
	touched.push_back(to);
      }
    }
    while(multi_saf_loop(bin, len, gls.size()-1));

    if(all){
      double sum = 0;
      for(int x=0; x<dim; x++)
	sum += inner[x];
      ll += log(sum);
      for(int x=0; x<dim; x++){
	post[x] += inner[x]/sum;
	inner[x] = 0;
      }
      continue;
    }
    //only with -fold can the touched values come out of order
    if(!sorted)
      std::sort(touched.begin(), touched.end());
    double sum = 0;
    for(size_t i=0; i<touched.size(); i++)
      sum += inner[touched[i]];
    ll += log(sum);
    for(size_t i=0; i<touched.size(); i++){
      size_t x = touched[i];
      post[x] += inner[x]/sum;
      inner[x] = 0;
      seen[x] = 0;
    }
  }
  if(loglik)
    *loglik += ll;
}

template <typename T>
void *like_slave(void *p)
{
  emPars<T> &pars = emp[(size_t) p];
  pars.lik = lik(pars.sfs, pars.gls, pars.from, pars.to);
  pthread_exit(NULL);
}

template <typename T>
double like_master(int nThreads)
{
  normalize(emp[0].sfs,emp[0].dim);
  for(size_t i=0;i<nThreads;i++){
    int rc = pthread_create(&thd[i],NULL,like_slave<T>,(void*) i);
    if(rc){
      fprintf(stderr,"Error creating thread\n");
      exit(1);
    }
    
  }
  for(int i=0;i<nThreads;i++)
    pthread_join(thd[i], NULL);
    
  double res=0;
  for(int i=0;i<nThreads;i++){
    //    fprintf(stderr,"lik=%f\n",emp[i].lik);
    res += emp[i].lik;
  
  }
  return res;
}

template <typename T>
void *emStep_slave(void *p)
{
  emPars<T> &pars = emp[(size_t) p];
  pars.lik = 0;
  emStep<T>(pars.sfs, pars.gls, pars.post, pars.from, pars.to, pars.dim, pars.inner, emStepLik?&pars.lik:NULL);
  pthread_exit(NULL);
}

template<typename T>
void emStep_master(double *post,int nThreads){
  for(size_t i=0;i<nThreads;i++){
    int rc = pthread_create(&thd[i],NULL,emStep_slave<T>,(void*) i);
    if(rc){
      fprintf(stderr,"Error creating thread\n");
      exit(1);
    }
    
  }
  for(int i=0;i<nThreads;i++)
    pthread_join(thd[i], NULL);
    
  memcpy(post,emp[0].post,emp[0].dim*sizeof(double));
  for(int i=1;i<nThreads;i++){
    for(int j=0;j<emp[0].dim;j++)
      post[j] += emp[i].post[j];
  }
  
  for(int j=0;j<emp[0].dim;j++)
    if(bootnSites)
      post[j] /= double(bootnSites);
    else
      post[j] /= double(emp[0].gls[0]->x);//nspope; rescale *after* threads have merged
}

template<typename T>
emPars<T> *setThreadPars(std::vector<Matrix<T> * > &gls,double *sfs,int nThreads,int dim,size_t nSites)
{
  //  fprintf(stderr,"nSites:%d\n",nSites);
  emPars<T> *temp = new emPars<T>[nThreads];
  size_t blockSize = nSites/nThreads;
  for(int i=0;i<nThreads;i++){
    temp[i].threadId = i;
    temp[i].gls=gls;
    temp[i].from =0;
    temp[i].to=blockSize;
    temp[i].sfs = sfs;
    temp[i].post=new double[dim];
    temp[i].inner=new double[dim]();//emStep needs it to be 0
    temp[i].dim = dim;
  }
  //redo the from,to
  for(int i=1;i<nThreads;i++){
    temp[i].from = temp[i-1].to;
    temp[i].to = temp[i].from+blockSize;
  }
  //fix last end point
  temp[nThreads-1].to=nSites;
  
  thd= new pthread_t[nThreads];
  return temp;
}

template<typename T>
void destroy(emPars<T> *a,int nThreads)
{
  for(int i=0;i<nThreads;i++){
    delete [] a[i].inner;
    delete [] a[i].post;
  }
  delete [] a;
  delete [] thd;
}

template <typename T>
double em(double *sfs,double tole,int maxIter,int nThreads,int dim,std::vector<Matrix<T> *> &gls,int verbose){
  if(bootnSites)
    emp = setThreadPars<T>(gls,sfs,nThreads,dim,bootnSites);
  else
    emp = setThreadPars<T>(gls,sfs,nThreads,dim,gls[0]->x);
  fprintf(stderr,"------------\n");
  double oldLik,lik;
  oldLik = like_master<T>(nThreads);
  
  fprintf(stderr,"startlik=%f\n",oldLik);fflush(stderr);
  if(verbose){
    fprintf(stdout,"%d\t%f",-1,oldLik);
    for(int i=0;i<dim;i++)
      fprintf(stdout,"\t%f",sfs[i]);
    fprintf(stdout,"\n");
  }

  //on the heap, dim can be large (101^3 for 3 pops with nChr 100)
  std::vector<double> tmpv(dim);
  double *tmp = &tmpv[0];
  std::vector<double> expected(sfs,sfs+dim);
  //the sfs and likelihood of the last whole iteration, given when interrupted
  std::vector<double> good(sfs,sfs+dim);
  double goodLik = oldLik;
  nEmIter = 0;

  for(int it=0;SIG_COND&&it<maxIter;it++) {
    emStep_master<T>(tmp,nThreads);
    double sr2 = 0;
    double exp_diff = 0;
    int exp_which_diff = -1;
    for(int i=0;i<dim;i++){
      sr2 += (sfs[i]-tmp[i])*(sfs[i]-tmp[i]);
      sfs[i]= tmp[i];
      double tmpdiff = fabs(tmp[i]*gls[0]->x-expected[i]);
      if(tmpdiff>exp_diff){
        exp_diff = tmpdiff;
        exp_which_diff = i;
      }
      expected[i] = gls[0]->x*tmp[i];
    }

    lik = like_master<T>(nThreads);
    if(SIG_COND==0)
      break;
    memcpy(&good[0],sfs,sizeof(double)*dim);
    goodLik = lik;
    nEmIter = it+1;

    fprintf(stderr,"[%d] lik=%f diff=%e sr:%e nsites_difference[%d]: %e\n",it,lik,fabs(lik-oldLik),sr2,exp_which_diff,exp_diff);
    if(verbose){
      fprintf(stdout,"%d\t%f",it,lik);
      for(int i=0;i<dim;i++)
        fprintf(stdout,"\t%f",sfs[i]);
      fprintf(stdout,"\n");
    }
    if((fabs(lik-oldLik)<tole)||(0&&(sqrt(sr2)<tole))){//should update simfiles...
      oldLik=lik;
      break;
    }
    oldLik=lik;
  }
  if(SIG_COND==0){
    memcpy(sfs,&good[0],sizeof(double)*dim);
    oldLik = goodLik;
  }
  destroy<T>(emp,nThreads);
  return oldLik;
}


template <typename T>
double emAccl(double *p,double tole,int maxIter,int nThreads,int dim,std::vector<Matrix<T> *> &gls,int useSq,int verbose){
  if(bootnSites)
    emp = setThreadPars<T>(gls,p,nThreads,dim,bootnSites);
  else
    emp = setThreadPars<T>(gls,p,nThreads,dim,gls[0]->x);
  //double *p contains the 'start' that is used for em step and needs to be updated
  fprintf(stderr,"------------\n");
  double oldLik,lik;
  oldLik = like_master<T>(nThreads);

  fprintf(stderr,"startlik=%f\n",oldLik);fflush(stderr);
  if(verbose){
    fprintf(stdout,"%d\t%f",-1,oldLik);
    for(int i=0;i<dim;i++)
      fprintf(stdout,"\t%f",p[i]);
    fprintf(stdout,"\n");
  }

  double *p1 = new double[dim];// first guess
  double *p2 = new double[dim];// second guess
  double *q1 = new double[dim];
  double *q2 = new double[dim];
  double *pnew = new double[dim];//final guess
  double *oldp = new double[dim];
  double *tmp = new double[dim];
  int stepMax = 1;
  int mstep = 4;
  int stepMin = 1;

  int iter =0;
  std::vector<double> expected(p,p+dim);//on the heap, dim can be large
  int lastInsta = -1;
  //the sfs and likelihood of the last whole iteration, given when interrupted
  std::vector<double> good(p,p+dim);
  double goodLik = oldLik;
  nEmIter = 0;

  while(SIG_COND&&iter<maxIter){
    emStep_master<T>(p1,nThreads);
    iter++;
    double sr2 =0;
    for(size_t i=0;i<dim;i++){
      q1[i] = p1[i]-p[i];
      sr2 += q1[i]*q1[i];
    }
    // oldp,p1,p2,pnew
    memcpy(oldp,p,sizeof(double)*dim);
    memcpy(p,p1,sizeof(double)*dim);  
    if(sqrt(sr2)<tole){
      fprintf(stderr,"\t-> Breaking EM(sr2) at iter:%d, sqrt(sr2):%e\n",iter,sqrt(sr2));
      break;
    }
    emStep_master<T>(p2,nThreads);
    iter++;


    double sq2 =0;
    for(size_t i=0;i<dim;i++){
      q2[i] = p2[i]-p1[i];
      sq2 += q2[i]*q2[i];
    }

    if(sqrt(sq2)<tole){
      fprintf(stderr,"\t-> Breaking EM(sq2) at iter:%d, sqrt(sq2):%e\n",iter,sqrt(sq2));
      break;
    }
    double sv2=0;
    for(size_t i=0;i<dim;i++)
      sv2 += (q2[i]-q1[i])*(q2[i]-q1[i]);

    double alpha = sqrt(sr2/sv2);
    alpha =std::max(stepMin*1.0,std::min(1.0*stepMax,alpha));

    //the magical step
    double ts =0;
    for(size_t j=0;j<dim;j++){
      pnew[j] = oldp[j] + 2.0 * alpha * q1[j] + alpha*alpha * (q2[j] - q1[j]);
      ts += pnew[j];
    }
    if(fabs(1-ts)>1e-8)
      fprintf(stderr,"\t-> Sum of parameters is not one? This could be due to loss of precision value:%e 1-value:%e \n",ts,1-ts);

#if 1 //fix for going out of bound
    int printOutOfBounds = 0;
    for(size_t j=0;j<dim;j++){
      if(pnew[j]<ttol){
        printOutOfBounds =1;
        pnew[j]=ttol;
      }if(pnew[j]>1-ttol){
        printOutOfBounds =1;
        pnew[j]=1-ttol;
      }
    }

    if(printOutOfBounds){
      if(lastInsta==-1)
	lastInsta = iter;
      if(lastInsta!=iter-2)
	fprintf(stderr,"\t-> Instability detected, accelerated guess is too close to bound or outside will fallback to regular EM for this step\n");
      lastInsta = iter;
    }
#endif

    int extra =0;
    if(printOutOfBounds==0&&fabs(alpha-1) >0.01){
      //this is clearly to stabilize
      //      double tmp[dim];
      memcpy(p,pnew,sizeof(double)*dim);
      emStep_master<T>(tmp,nThreads);
      memcpy(pnew,tmp,sizeof(double)*dim);
      extra =1;
      iter++;
    }
    memcpy(p,pnew,sizeof(double)*dim);

    //like_master is using sfs[] to calculate like
    lik = like_master<T>(nThreads);
    if(lik<oldLik||printOutOfBounds==1){
      if(printOutOfBounds==0)
        fprintf(stderr,"\t-> New like is worse? new:%e old:%e diff:%e will skip accelerated EM in this round\n",lik,oldLik,lik-oldLik);
      memcpy(p,p2,sizeof(double)*dim);
      lik = like_master<T>(nThreads);
      stepMax =1;
      mstep=4;
      stepMin =1;
      if(extra)//if have been doing the stabilizing step
        iter--;
    }
    double exp_diff = 0;
    int exp_which_diff = -1;
    for(int i=0;i<dim;i++){
      double tmpdiff = fabs(p[i]*gls[0]->x-expected[i]);
      if(tmpdiff>exp_diff){
        exp_diff = tmpdiff;
        exp_which_diff = i;
      }
      expected[i] = gls[0]->x*p[i];
    }    
    fprintf(stderr,"lik[%d]=%f diff=%e alpha:%f sr2:%e nsites_difference[%d]: %e\n",iter,lik,fabs(lik-oldLik),alpha,sr2,exp_which_diff,exp_diff);
    if(verbose){
      fprintf(stdout,"%d\t%f",iter,lik);
      for(int i=0;i<dim;i++)
        fprintf(stdout,"\t%f",p[i]);
      fprintf(stdout,"\n");
    }
    if(std::isnan(lik)) {
      //this should not happen
      fprintf(stderr,"\t-> Observed NaN in accelerated EM, will use last reliable value. Consider using as input for ordinary em\n");
      fprintf(stderr,"\t-> E.g ./realSFS -sfs current.output -m 0 >new.output\n");//thanks morten rasmussen
      memcpy(p,p2,sizeof(double)*dim);
      break;
    }

#if 1
    if(fabs(lik-oldLik)<tole){
      oldLik=lik;
      break;
    }
    oldLik=lik;
#endif
    if (alpha == stepMax) 
      stepMax = mstep * stepMax;
    if(stepMin<0 &&alpha==stepMin)
      stepMin = mstep*stepMin;
    if(SIG_COND){
      memcpy(&good[0],p,sizeof(double)*dim);
      goodLik = oldLik;
      nEmIter = iter;
    }
  }
  if(SIG_COND==0){
    memcpy(p,&good[0],sizeof(double)*dim);
    oldLik = goodLik;
  }
  destroy<T>(emp,nThreads);
  delete [] p1;
  delete [] p2;
  delete [] q1;
  delete [] q2;
  delete [] pnew;
  delete [] oldp;
  delete [] tmp;
  return oldLik;
}

//Fisher-Yates shuffle of the order of the sites, the same order for all populations. With
//-bootstrap the list of sampled sites is shuffled, otherwise the rows of the matrices are swapped
//(no copy of the data, readGL reallocates a row if it is too short for the next site)
template <typename T>
void shuffleSites(std::vector<Matrix<T> *> &gls,size_t nSites){
  for(size_t i=nSites-1;i>0;i--){
    size_t r = ((size_t)lrand48()<<31)|(size_t)lrand48();//lrand48 gives 31 bits
    size_t j = r%(i+1);
    if(bootstrap)
      std::swap(bootstrap[i],bootstrap[j]);
    else
      for(size_t p=0;p<gls.size();p++)
        std::swap(gls[p]->mat[i],gls[p]->mat[j]);
  }
}

//let the threads use the sites [from,to)
void setThreadRange(int nThreads,size_t from,size_t to){
  size_t n = to-from;
  for(int i=0;i<nThreads;i++){
    emp[i].from = from+n*i/nThreads;
    emp[i].to = from+n*(i+1)/nThreads;
  }
}

//Window EM does an em step for each of many small blocks, and starting the threads for every
//step took much of the time. emPool starts nThreads-1 threads once, the calling thread works too.
//A step is split into at most maxChunks chunks that the threads take one at a time, so a thread
//that is slowed down (by another process, or the kernel moving its memory to the other numa node)
//does not hold up the others. Every chunk has its own posterior and log likelihood, summed in the
//order of the chunks, so the result does not depend on which thread did a chunk nor on nThreads.
//Between steps the threads spin a little (the next step comes after a few microseconds) and then
//sleep, so they don't take the cpu from others when they wait longer
static inline void cpuRelax(){
#if defined(__x86_64__) || defined(__i386__)
  __builtin_ia32_pause();
#elif defined(__aarch64__)
  __asm__ __volatile__("yield");
#endif
}

template <typename T>
struct emPool{
  enum{maxChunks = 100};
  int nThreads;
  int dim;
  size_t stride;//doubles for each chunk: the posterior and the log likelihood, whole cache lines
  std::vector<double> chunkBuf;
  size_t from,to;//the sites of the step
  int nChunks;
  //read and written with __atomic
  unsigned gen;//the number of the step
  int next;//the next chunk
  int done;//threads done with the step
  int stop;
  pthread_mutex_t mtx;
  pthread_cond_t cond;
  int nSleep;//threads sleeping on cond, under mtx
  struct Arg{ emPool *pool; int i; };
  std::vector<Arg> args;
  std::vector<pthread_t> th;

  //thread i takes chunks until there are none left
  void work(int i){
    emPars<T> &pars = emp[i];
    size_t n = to-from;
    int c;
    while((c=__atomic_fetch_add(&next,1,__ATOMIC_RELAXED))<nChunks){
      double *buf = &chunkBuf[c*stride];
      buf[dim] = 0;
      emStep<T>(pars.sfs, pars.gls, buf, from+n*c/nChunks, from+n*(c+1)/nChunks, dim, pars.inner, &buf[dim]);
    }
  }

  static void *worker(void *p){
    Arg *a = (Arg*) p;
    emPool *pool = a->pool;
    unsigned my = 0;//the last step done
    while(1){
      unsigned g;
      int spins = 0;
      while((g=__atomic_load_n(&pool->gen,__ATOMIC_ACQUIRE))==my){
        if(++spins<(1<<14)){
          cpuRelax();
          continue;
        }
        pthread_mutex_lock(&pool->mtx);
        pool->nSleep++;
        while(__atomic_load_n(&pool->gen,__ATOMIC_ACQUIRE)==my)
          pthread_cond_wait(&pool->cond,&pool->mtx);
        pool->nSleep--;
        pthread_mutex_unlock(&pool->mtx);
      }
      my = g;
      if(__atomic_load_n(&pool->stop,__ATOMIC_ACQUIRE))
        return NULL;
      pool->work(a->i);
      __atomic_add_fetch(&pool->done,1,__ATOMIC_RELEASE);
    }
  }

  //start the next step
  void go(){
    __atomic_store_n(&done,0,__ATOMIC_RELAXED);
    pthread_mutex_lock(&mtx);
    __atomic_add_fetch(&gen,1,__ATOMIC_RELEASE);
    if(nSleep>0)
      pthread_cond_broadcast(&cond);
    pthread_mutex_unlock(&mtx);
  }

  emPool(int n,int d):nThreads(n),dim(d),from(0),to(0),nChunks(0),gen(0),next(0),done(0),stop(0),nSleep(0),args(n),th(n){
    stride = (dim+1+7)/8*8;
    chunkBuf.resize(stride*maxChunks);
    pthread_mutex_init(&mtx,NULL);
    pthread_cond_init(&cond,NULL);
    for(int i=1;i<nThreads;i++){
      args[i].pool = this;
      args[i].i = i;
      if(pthread_create(&th[i],NULL,worker,(void*)&args[i])){
        fprintf(stderr,"Error creating thread\n");
        exit(1);
      }
    }
  }
  ~emPool(){
    __atomic_store_n(&stop,1,__ATOMIC_RELEASE);
    go();
    for(int i=1;i<nThreads;i++)
      pthread_join(th[i],NULL);
    pthread_mutex_destroy(&mtx);
    pthread_cond_destroy(&cond);
  }

  //an em step on the sites [f,t) with the sfs of emp: the posterior in post, scaled as
  //emStep_master does it, returns the log likelihood
  double step(double *post,size_t f,size_t t){
    from = f;
    to = t;
    nChunks = t-f<(size_t)maxChunks ? (int)(t-f) : maxChunks;
    __atomic_store_n(&next,0,__ATOMIC_RELAXED);
    go();
    work(0);
    while(__atomic_load_n(&done,__ATOMIC_ACQUIRE)<nThreads-1)
      cpuRelax();
    double lik = 0;
    memset(post,0,sizeof(double)*dim);
    for(int c=0;c<nChunks;c++){
      double *buf = &chunkBuf[c*stride];
      for(int x=0;x<dim;x++)
        post[x] += buf[x];
      lik += buf[dim];
    }
    double nSites = bootnSites ? bootnSites : emp[0].gls[0]->x;
    for(int x=0;x<dim;x++)
      post[x] /= nSites;
    return lik;
  }
};

//window EM (Rasmussen et al. 2022, winsfs). The sites are shuffled and split into nBlocks
//blocks. For each block an EM step is done with the current sfs, and the current sfs is the
//mean of the estimates from the last winSize blocks. The log likelihood of an epoch (all
//blocks) is the sum of the log likelihoods of the blocks, each with the sfs used for its EM
//step (as winsfs, so no extra pass over the data). Stop when the log likelihood per site
//changes less than tole between two epochs. Returns the log likelihood of all sites
template <typename T>
double emWindow(double *sfs,double tole,int maxEpochs,int nBlocks,int winSize,int nThreads,int dim,std::vector<Matrix<T> *> &gls,int verbose){
  int nBlocksArg = nBlocks;
  size_t nSites = bootnSites?bootnSites:gls[0]->x;
  if((size_t)nBlocks>nSites)
    nBlocks = nSites;
  if(winSize>nBlocks)
    winSize = nBlocks;
  emp = setThreadPars<T>(gls,sfs,nThreads,dim,nSites);
  double t0 = wallTime();
  //the sites of every block: a range of mat
  std::vector<size_t> blockFrom,blockTo;
  RowArena<T> *ar = gls[0]->arena;
  if(!bootstrap&&ar&&ar->nLanes()==nBlocksArg){
    //the rows were put in nBlocks lanes (blocks) while they were read, with the pointers of a
    //block in a range of mat and the rows next to each other in memory. Empty blocks (fewer
    //sites than blocks) are left out
    ar->ranges(nSites,blockFrom,blockTo);
    fprintf(stderr,"\t-> The sites were put in %lu blocks at random while they were read (-seed)\n",blockFrom.size());
  }else{
    //bootstrap: the shuffled sites in nBlocks blocks of the same size
    shuffleSites<T>(gls,nSites);
    for(int b=0;b<nBlocks;b++){
      blockFrom.push_back(nSites*b/nBlocks);
      blockTo.push_back(nSites*(b+1)/nBlocks);
    }
    fprintf(stderr,"\t-> Shuffled the sites in %.1f s\n",wallTime()-t0);
  }
  nBlocks = blockFrom.size();
  if(winSize>nBlocks)
    winSize = nBlocks;
  fprintf(stderr,"------------\n\t-> Window EM on %lu sites: %d blocks of about %lu sites, window of %d blocks\n",nSites,nBlocks,nSites/nBlocks,winSize);

  //the estimates from the last winSize blocks, all start as the start sfs
  normalize(sfs,dim);
  std::vector<double> window((size_t)winSize*dim);
  for(int w=0;w<winSize;w++)
    memcpy(&window[(size_t)w*dim],sfs,sizeof(double)*dim);
  int atWin = 0;
  std::vector<double> post(dim);

  //the first epoch is never the last, there is nothing to compare it with
  double oldLik = -INFINITY;
  //the sfs and likelihood of the last whole epoch, given when interrupted
  std::vector<double> good(sfs,sfs+dim);
  double goodLik = oldLik;
  nEmIter = 0;
  emIterName = "epoch";
  emStepLik = 1;
  emPool<T> *pool = new emPool<T>(nThreads,dim);

  for(int ep=0;SIG_COND&&ep<maxEpochs;ep++){
    double tEpoch = wallTime();
    double epochLik = 0;
    for(int b=0;SIG_COND&&b<nBlocks;b++){
      epochLik += pool->step(&post[0],blockFrom[b],blockTo[b]);
      normalize(&post[0],dim);
      memcpy(&window[(size_t)atWin*dim],&post[0],sizeof(double)*dim);
      atWin = (atWin+1)%winSize;
      for(int i=0;i<dim;i++){
        double sum = 0;
        for(int w=0;w<winSize;w++)
          sum += window[(size_t)w*dim+i];
        sfs[i] = sum/winSize;
      }
    }
    if(SIG_COND==0)
      break;
    double lik = epochLik/nSites;
    memcpy(&good[0],sfs,sizeof(double)*dim);
    goodLik = lik;
    nEmIter = ep+1;
    double diff = fabs(lik-oldLik);
    fprintf(stderr,"[epoch %d] lik(per site)=%.10f diff=%e time=%.1fs\n",ep+1,lik,diff,wallTime()-tEpoch);
    if(verbose){
      fprintf(stdout,"%d\t%f",ep,lik*nSites);
      for(int i=0;i<dim;i++)
        fprintf(stdout,"\t%f",sfs[i]);
      fprintf(stdout,"\n");
    }
    oldLik = lik;
    if(diff<tole)
      break;
  }
  delete pool;
  emStepLik = 0;
  if(SIG_COND==0){
    memcpy(sfs,&good[0],sizeof(double)*dim);
    oldLik = goodLik;
  }
  destroy<T>(emp,nThreads);
  return oldLik*nSites;
}

//the saf files hold log likelihoods: readdata reads them as they are (one thread) and expSites
//takes exp of them with nThreads threads, the same as readGL with scale2norm
template <typename T>
struct expPars{
  std::vector<Matrix<T> *> *gls;
  std::vector<size_t> *from;//the pieces of mat with rows
  std::vector<size_t> *to;
  int t;//this thread does the pieces t, t+nThreads, ...
  int nThreads;
};

template <typename T>
void *expSites_slave(void *p){
  expPars<T> *ep = (expPars<T> *) p;
  std::vector<Matrix<T> *> &gls = *ep->gls;
  for(size_t i=0;i<gls.size();i++)
    for(size_t k=ep->t;k<ep->from->size();k+=ep->nThreads)
      for(size_t s=(*ep->from)[k];s<(*ep->to)[k];s++){
        T *row = gls[i]->mat[s];
        for(size_t j=0;j<row[1];j++)
          row[2+j] = exp(row[2+j]);
      }
  pthread_exit(NULL);
}

//the rows of the first nSites sites are in the ranges of mat given by the arena (one range, or
//one for each block of window EM). One range is split into nThreads pieces
template <typename T>
void expSites(std::vector<Matrix<T> *> &gls,size_t nSites,int nThreads){
  std::vector<size_t> from,to;
  gls[0]->arena->ranges(nSites,from,to);
  if(from.size()==1){
    size_t f = from[0], n = to[0]-from[0];
    from.clear();
    to.clear();
    for(int t=0;t<nThreads;t++){
      from.push_back(f+n*t/nThreads);
      to.push_back(f+n*(t+1)/nThreads);
    }
  }
  pthread_t th[nThreads];
  expPars<T> ep[nThreads];
  for(int t=0;t<nThreads;t++){
    ep[t].gls = &gls;
    ep[t].from = &from;
    ep[t].to = &to;
    ep[t].t = t;
    ep[t].nThreads = nThreads;
    if(pthread_create(&th[t],NULL,expSites_slave<T>,(void*) &ep[t])){
      fprintf(stderr,"Error creating thread\n");
      exit(1);
    }
  }
  for(int t=0;t<nThreads;t++)
    pthread_join(th[t],NULL);
}

void make_folder (size_t*& mapping, int*& weight, int*& keep, int fold, int* chr, int npop);

template <typename T>
int main_opt(args *arg){

  int chr[arg->saf.size()];
  for (int i=0; i<arg->saf.size(); ++i)
    chr[i] = arg->saf[i]->nChr;

  make_folder(foldremapper, foldfactors, foldkeep, arg->fold==1, chr, arg->saf.size());
  //the simple loops in emStep and lik for one or two populations when nothing is folded
  fast1d = arg->saf.size()==1;
  fast2d = arg->saf.size()==2;
  size_t nCells = 1;
  for(size_t i=0;i<arg->saf.size();i++)
    nCells *= chr[i]+1;
  for(size_t i=0;(fast1d||fast2d)&&i<nCells;i++)
    if(foldremapper[i]!=i||foldfactors[i]!=1)
      fast1d = fast2d = 0;

  std::vector<persaf *> &saf =arg->saf;
  for(int i=0;i<saf.size();i++)
    ASSERT(saf[i]->pos!=NULL&&saf[i]->saf!=NULL);

  //with 2 pops, also give the weighted fst from each 2d sfs, the same as 'fst stats' gives (#247)
  double *fstA = NULL;
  double *fstB = NULL;
  const char *fstName = arg->whichFst==0?"Reynolds":"Bhatia/Hudson";
  if(saf.size()==2){
    if(arg->fold==1)
      fprintf(stderr,"\t-> The fst from the 2d sfs is not given with -fold 1, use 'realSFS fst index' and 'realSFS fst stats'\n");
    else if(arg->whichFst==0||arg->whichFst==1)
      calcCoef((int)saf[0]->nChr,(int)saf[1]->nChr,&fstA,&fstB,arg->whichFst);
  }
  size_t nSites = arg->nSites;
  if(nSites == 0){//if no -nSites is specified
    nSites=calc_nsites(saf,arg);
  }

  // for v4 memory check doesn't apply... TODO: could guesstimate based on file size??
  if(fsizes<T>(saf,nSites)>getTotalSystemMemory()){
    fprintf(stderr,"\t-> Looks like you will allocate too much memory, consider starting the program with a lower -nSites argument\n"); 
    fprintf(stderr,"\t-> nSites: %lu\n",nSites);
  }
  float bytes_req_megs=(float) fsizes<T>(saf,nSites)/1024/1024;
  float mem_avail_megs =(float) getTotalSystemMemory()/1024/1024;//in percentile
  //fprintf(stderr,"en:%zu to:%f\n",bytes_req_megs,mem_avail_megs);
  fprintf(stderr,"\t-> The choice of -nSites will require atleast: %f megabyte memory, that is at least: %.2f%% of total memory\n",bytes_req_megs,bytes_req_megs*100/mem_avail_megs);
  
  std::vector<Matrix<T> *> gls;
  for(int i=0;i<saf.size();i++){
    gls.push_back(alloc<T>(nSites,saf[i]->nChr+1));
    //the rows in chunks of 16M values (64 MB). For window EM a lane of chunks of 1M values
    //for each block, so the sites of a block are next to each other in memory
    if(arg->emAccl==2&&arg->bootstrap==0&&arg->nBlocks>1){
      gls.back()->arena = new RowArena<T>(1<<20,arg->nBlocks,(unsigned long)arg->seed);
      //the pointers of a block are a range of mat, with room for nSites sites
      delete [] gls.back()->mat;
      size_t n = gls.back()->arena->setCap(nSites);
      gls.back()->mat = new T*[n];
      memset(gls.back()->mat,0,sizeof(T*)*n);
    }else
      gls.back()->arena = new RowArena<T>(16<<20);
  }

  int ndim=(int) parspace(saf);
  double *sfs=new double[ndim];

  //nspope; saf input is sorted by chromosome, and read in that order
  //so only need to track starting pos of each chrom in gls[0]
  //if ever saf input is allowed to be unsorted, -resample_chr will break
  std::vector<size_t> chrStart(1,0);

  //temp used for checking pos are in sync
  setGloc(saf,nSites);
  size_t nOptimized = 0;
  double tRead = wallTime();
  while(1) {
    //the log likelihoods, expSites below takes exp of them with all the threads
    int ret=readdata(saf,gls,nSites,arg->chooseChr,arg->start,arg->stop,NULL,NULL,arg->fl,0,0);//read nsites from data
    int b=0;  

    //fprintf(stderr,"\t\tRET:%d gls->x:%lu\n",ret,gls[0]->x);
    //-2 is the end of a chromosome (or of -r) and -3 the end of the data. Without -r a block
    //of -nSites sites can end at the end of a chromosome, then the next chromosome follows
    if(gls[0]->x==0&&(ret==-3||(ret==-2&&arg->chooseChr!=NULL)))
      break;

    if(ret==-2&&arg->bootstrap&&arg->resample_chr)//nspope; start pos for new chrom
      chrStart.push_back(gls[0]->x);

    {
      if(gls[0]->x!=nSites&&arg->chooseChr==NULL&&ret!=-3){
        //fprintf(stderr,"continue continue\n");
        continue;
      }
    }

    if(gls[0]->x==0)
      continue;
    
    double tExp = wallTime();
    expSites<T>(gls,gls[0]->x,arg->nThreads);
    fprintf(stderr,"\t-> Will run optimization on nSites: %lu (reading took %.1f s, exp %.1f s)\n",gls[0]->x,tExp-tRead,wallTime()-tExp);
    nOptimized += gls[0]->x;

    //nspope; calculate the first site and the number of sites for each chr. Chromosomes
    //without sites are left out: the end of the last chromosome is also in chrStart when
    //there are fewer sites than nSites (-sites, or sites that are not in all pops)
    std::vector<size_t> chrFirst;
    std::vector<size_t> chrSize;
    for(size_t i=0;i<chrStart.size();i++){
      size_t end = i+1<chrStart.size()?chrStart[i+1]:gls[0]->x;
      if(end>chrStart[i]){
        chrFirst.push_back(chrStart[i]);
        chrSize.push_back(end-chrStart[i]);
      }
    }
    std::vector<size_t> bootChr (chrFirst.size(), 0);
  
  neverusegoto:
    if(arg->bootstrap)
      fprintf(stderr,"Will do bootstrap replicate %d/%d\n",b+1,arg->bootstrap);
    if(arg->sfsfname.size()!=0){
      fprintf(stderr,"\t-> Reading SFS from file: \'%s\'\n",arg->sfsfname[0]);
      readSFS(arg->sfsfname[0],ndim,sfs);
    } else{
      if(arg->seed==-1||arg->emAccl==2){//window EM starts flat, as winsfs
	for(int i=0;i<ndim;i++)
	  //	  sfs[i] = ((double)(ndim))/(i+1);
	  sfs[i] = 1;
      }else{
	for(int i=0;i<ndim;i++){
	  sfs[i] = 0.5+drand48();//random start values, but not close to 0
	}
      }
    }
    if(foldremapper) {
#if 0
      fprintf(stdout,"SFSIN");
      for(int i=0;i<ndim;i++)
	fprintf(stdout,"%f\t",sfs[i]);
      fprintf(stdout,"\n");
#endif
      
      //this block is debug block for validating that the input sfs gets folded correctly
      std::vector<double> newtmp(ndim);//on the heap, ndim can be large
      for(int i=0;i<ndim;i++)
	newtmp[i] = 0;
      for(int i=0;i<ndim;i++){
	newtmp[foldremapper[i]] += sfs[i];
	//	fprintf(stderr,"%d %f\n",i,newtmp[i]);
      }
      for(int i=0;i<ndim;i++){
	//	fprintf(stdout,"%f ",newtmp[i]);
	sfs[i] = newtmp[i];
      }
    }
    normalize(sfs,ndim);
      
      if(bootstrap==NULL &&arg->bootstrap)
	bootstrap = new size_t[gls[0]->x];
      
      if(bootstrap){
        if(arg->resample_chr){//nspope; resample chromosomes, delete/reallocate bootstrap[], fill in sites
          size_t newNsites = 0;
          for(size_t i=0; i<bootChr.size(); i++){
            bootChr.at(i) = lrand48()%bootChr.size();
            newNsites += chrSize.at(bootChr.at(i));
          }
  	  fprintf(stderr,"\t-> Resampled %lu chromosomes to get %lu total sites\n",bootChr.size(),newNsites);
          delete [] bootstrap; bootstrap = NULL;//no leaks here
          bootstrap = new size_t[newNsites];
          bootnSites = newNsites;//doesn't equal gls[0]->x thus is defined globally and used by setThreadPars 
          size_t k=0;
          for(size_t i=0;i<bootChr.size();i++)
            for(size_t j=0;j<chrSize.at(bootChr.at(i));j++)
              bootstrap[k++] = chrFirst.at(bootChr.at(i))+j;
          std::sort(bootstrap,bootstrap+newNsites);
        }else{
	  for(size_t i=0;i<gls[0]->x;i++)
	    bootstrap[i] = lrand48() % gls[0]->x;
	  std::sort(bootstrap,bootstrap+gls[0]->x);
        }
      }
      double lik;

      double tEM = wallTime();
      if(arg->emAccl==0)
        lik = em<float>(sfs,arg->tole,arg->maxIter,arg->nThreads,ndim,gls,arg->verbose);
      else if(arg->emAccl==2)
        lik = emWindow<float>(sfs,arg->tole,arg->maxEpochs,arg->nBlocks,arg->winSize,arg->nThreads,ndim,gls,arg->verbose);
      else
        lik = emAccl<float>(sfs,arg->tole,arg->maxIter,arg->nThreads,ndim,gls,arg->emAccl,arg->verbose);

      if(SIG_COND==0&&nEmIter==0){
        fprintf(stderr,"\t-> Interrupted before the first EM iteration finished, no sfs is written\n");
        exit(1);
      }
      fprintf(stderr,"likelihood: %f (the EM took %.1f s)\n",lik,wallTime()-tEM);
      fprintf(stderr,"------------\n");

      // TODO: nsp check this. When bootstrapping contigs the number of sites can change.
      for(int x=0;x<ndim;x++)
        if (bootnSites)
          fprintf(stdout, "%f ", foldkeep[x]*bootnSites*sfs[x]);
        else
          fprintf(stdout, "%f ", foldkeep[x]*gls[0]->x*sfs[x]);
      fprintf(stdout,"\n");
      fflush(stdout);
      if(SIG_COND==0){
        fprintf(stderr,"\t-> Interrupted: the sfs is from %s %d (likelihood %f) and has not converged, it can be continued with -sfs\n",emIterName,nEmIter,lik);
        exit(1);
      }
      //on stderr, stdout is the sfs file
      if(fstA)
        fprintf(stderr,"\t-> Fst (weighted, %s) from the 2d sfs: %f\n",fstName,sfsFst(sfs,fstA,fstB,ndim));

      if(++b<arg->bootstrap)
        goto neverusegoto;

      for(int i=0;i<gls.size();i++)
        gls[i]->x =0;
      tRead = wallTime();//the reading of the next block of sites starts here

      if(ret==-2&&arg->chooseChr!=NULL)
        break;
      if(arg->onlyOnce)
        break;
      if(ret==-3)
        break;
  }
  if(nOptimized==0){
    fprintf(stderr,"\t-> No sites to use (check -r and -sites)\n");
    exit(1);
  }
  delete [] fstA;
  delete [] fstB;
  delGloc(saf,nSites);
  destroy(gls,nSites);
  destroy_args(arg);
  delete [] sfs;
  
  fprintf(stderr,"\n\t-> NB output is no longer log probs of the frequency spectrum!\n");
  fprintf(stderr,"\t-> Output is now simply the expected values! \n");
  fprintf(stderr,"\t-> You can convert to the old format simply with log(norm(x))\n");
  fprintf(stderr,"\n\t-> Please check that it has converged!\n\t-> You can add start new optimization by supplying -sfs FILE, where is >FILE from this run\n\t-> -maxIter INT -tole FLOAT\n");

  if(foldremapper)
    delete [] foldremapper;
  if(foldfactors)
    delete [] foldfactors;
  if(foldkeep)
    delete [] foldkeep;
  return 0;
}

template int main_opt<float>(args *arg);
