#include <cstdlib>
#include <cstdio>
#include <cmath>
#include <htslib/bgzf.h>

#include <cstring>
#include "safstat.h"
#include "realSFS_args.h"
//#include "realSFS.h"
//lazy binomial
int choose(int n,int m){
  if(n==2&&m==2)
    return 1;
  else if(n==3&&m==2)
    return 3;
  else{
    fprintf(stderr,"\t-> For computing the pairwise fst, the recommended approach is to do these pairwise for each population rather than one joint.\n\t-> If not only the sites that are shared among all populations will be used\n");
    exit(1);
  }
  return -1;
}
int choose(size_t n,int m){
  return choose((int)n,m);
}
void calcpbs(double fstW[3]){
  double p01 = -log(1.0-fstW[0]);
  double p02 = -log(1.0-fstW[1]);
  double p12 = -log(1.0-fstW[2]);
  fstW[0] = (p01+p02-p12)/2.0;
  fstW[1] = (p12+p01-p02)/2.0;
  fstW[2] = (p12+p02-p01)/2.0;


}

void reynoldFst(int sfs1,int sfs2,double **aMat,double **bMat){
  fprintf(stderr,"\t-> [%s] sfs1:%d sfs2:%d dimspace:%d \n",__FUNCTION__,sfs1,sfs2,(sfs1+1)*(sfs2+1));
  *aMat = new double[(sfs1+1)*(sfs2+1)];
  *bMat = new double[(sfs1+1)*(sfs2+1)];
  int at=0;
  for(int a1=0;a1<=sfs1;a1++)
    for(int a2=0;a2<=sfs2;a2++){
      double p1 = 1.0 * a1/(1.0*sfs1);
      double p2 = 1.0 * a2/(1.0*sfs2);
      double q1 = 1 - p1;
      double q2 = 1 - p2;
      double alpha1 = 1 - (p1*p1 + q1*q1);
      double alpha2 = 1 - (p2*p2 + q2*q2);
      
      //4.0 so the denominator is not an int, which overflows for more than 645 chromosomes
      double al =  0.5 * ( pow(p1-p2,2.0) + pow(q1-q2,2)) - (sfs1+sfs2) *  (sfs1*alpha1 + sfs2*alpha2) / (4.0*sfs1*sfs2*(sfs1+sfs2-1));
      double bal = 0.5 * ( pow(p1-p2,2) + pow(q1-q2,2)) + (4.0*sfs1*sfs2-sfs1-sfs2)*(sfs1*alpha1 + sfs2*alpha2) / (4.0*sfs1*sfs2*(sfs1+sfs2-1));
      (*aMat)[at] = al;
      (*bMat)[at] = bal;
      //      fprintf(stderr,"p1:%f p2:%f q1:%f q2:%f alhpa1:%f alpha:%f al:%f bal:%f\n",p1,p2,q1,q2,alpha1,alpha2,al,bal);
      at++;
    }
}
void bhatiaFst(int sfs1,int sfs2,double **aMat,double **bMat){
  fprintf(stderr,"\t-> [%s] sfs1:%d sfs2:%d dimspace:%d \n",__FUNCTION__,sfs1,sfs2,(sfs1+1)*(sfs2+1));
  *aMat = new double[(sfs1+1)*(sfs2+1)];
  *bMat = new double[(sfs1+1)*(sfs2+1)];
  int at=0;
  for(int a1=0;a1<=sfs1;a1++)
    for(int a2=0;a2<=sfs2;a2++){
      double p1 = 1.0 * a1/(1.0*sfs1);
      double p2 = 1.0 * a2/(1.0*sfs2);

      //sample size correction
      (*aMat)[at] = (p1-p2)*(p1-p2)-((p1*(1.0-p1))/((double)sfs1-1))-((p2*(1.0-p2))/((double)sfs2-1.0));
      (*bMat)[at] = p1*(1.0-p2)+p2*(1.0-p1);
      //fprintf(stderr,"(%d,%d) p1:%f p2:%f al:%f bal:%f\n",a1,a2,p1,p2,(*aMat)[at],(*bMat)[at]);
      at++;
    }
}
void calcCoef(int sfs1,int sfs2,double **aMat,double **bMat,int whichFst){
  if(whichFst==0)
    reynoldFst(sfs1,sfs2,aMat,bMat);
  else if(whichFst==1)
    bhatiaFst(sfs1,sfs2,aMat,bMat);
  else{
    fprintf(stderr,"\t-> Fst option is not implemented\n");
    exit(1);
  }

}

//fst index gives each site a=sum(post*aMat) and b=sum(post*bMat), and the weighted fst is sum(a)/sum(b).
//At convergence of the em, the 2d sfs is the sum of the posteriors over the sites, so sum(sfs*aMat)/sum(sfs*bMat)
//is the same weighted fst. The sfs doesn't have to be normalized
double sfsFst(const double *sfs,const double *aMat,const double *bMat,size_t ndim){
  double a = 0;
  double b = 0;
  for(size_t i=0;i<ndim;i++){
    a += sfs[i]*aMat[i];
    b += sfs[i]*bMat[i];
  }
  return a/b;
}

void block_coef(Matrix<float > *gl1,Matrix<float> *gl2,double *prior,double *a1,double *b1,std::vector<double> &ares,std::vector<double> &bres,int *remap,int *rescal){
  if(prior==NULL) exit(1);

  double snyd1[gl1->y];
  double snyd2[gl2->y];
  
  double tre[3]={0,0,0};//a/b,sum(a),sum(0)
  for(int s=0;s<gl1->x;s++){
    for(int i=0;i<gl1->y;i++)
      snyd1[i] = 0;
    for(int i=0;i<gl2->y;i++)
      snyd2[i] = 0;
 
    int inc =0 ;
    double tmp[(gl1->y+1)*(gl2->y+1)];
    for(int jj=0;jj<(gl1->y+1)*(gl2->y+1);jj++)
      tmp[jj] = 0;

  
    int k=gl1->mat[s][0];
    for(int i=0;i<gl1->mat[s][1];i++)
      snyd1[k++] = gl1->mat[s][2+i];
    k=gl2->mat[s][0];
    for(int i=0;i<gl2->mat[s][1];i++)
      snyd2[k++] = gl2->mat[s][2+i];
    
    for(int i=0;i<gl1->y;i++){
      for(int j=0;j<gl2->y;j++){
	tmp[remap[inc]] += prior[remap[inc]]* snyd1[i] *snyd2[j]*rescal[inc];
	inc++;
      }
    }
    //    exit(0);
    double as=0;
    double bs=0;
    void normalize(double *,size_t);
    normalize(tmp,inc);
    for(int i=0;i<inc;i++){
      as += a1[i]*tmp[i];
      bs += b1[i]*tmp[i];
    }
    tre[0] += as/bs;
    tre[1] += as;
    tre[2] += bs;
    ares.push_back(as);
    bres.push_back(bs);
      
    //    fprintf(stdout,"%f %f\n",as,bs);
    
  }
  //  fprintf(stderr,"bres.size:%lu\n",bres.size());
  // fprintf(stderr,"u:%f w:%f\n",tre[0]/(1.0*gl1->x),tre[1]/tre[2]);
}

#include "fstreader.h"
int fst_print(int argc,char **argv){
  if(argc==0){
    fprintf(stderr,"Usage:\n\trealSFS fst print [options] PREFIX.fst.idx\n");
    fprintf(stderr,"Options:\n");
    fprintf(stderr,"\t-r chrom[:start-end]\t(print only sites in specified region)\n");
    fprintf(stderr,"Notes:\n");
    fprintf(stderr,"\tWrites chr, pos and for each pair of populations the per site values a and b; the weighted Fst is sum(a)/sum(b).\n");
  }//no return: perfst_init gives the error and exits with 1

  char *bname = *argv;
  fprintf(stderr,"\t-> Assuming idxname:%s\n",bname);
  perfst *pf = perfst_init(bname);
  writefst_header(stderr,pf);  
  args *pars = getArgs(--argc,++argv);  
  int *ppos = NULL;
  //  fprintf(stderr,"\t->choose:%d \n",choose((int)pf->names.size(),2));
  double **ares = new double*[choose((int)pf->names.size(),2)];
  double **bres = new double*[choose((int)pf->names.size(),2)];
  for(myFstMap::iterator it=pf->mm.begin();it!=pf->mm.end();++it){
    if(pars->chooseChr!=NULL){
      it = pf->mm.find(pars->chooseChr);
      if(it==pf->mm.end()){
	fprintf(stderr,"\t-> Problem finding chr: \"%s\"\n",pars->chooseChr);
	exit(1);
      }
      if(it->second.nSites==0){
	fprintf(stderr,"\t-> No data for chr: \"%s\"\n",pars->chooseChr);
	break;
      }
    }
    if(it->second.nSites==0)
      continue;
    my_bgzf_seek(pf->fp,it->second.off,SEEK_SET);
    ppos = new int[it->second.nSites];
    
    my_bgzf_read(pf->fp,ppos,sizeof(int)*it->second.nSites);
    for(int i=0;i<choose((int)pf->names.size(),2);i++){
      ares[i] = new double[it->second.nSites];
      bres[i] = new double[it->second.nSites];
      my_bgzf_read(pf->fp,ares[i],sizeof(double)*it->second.nSites);
      my_bgzf_read(pf->fp,bres[i],sizeof(double)*it->second.nSites);
    }
    


    size_t first=0;
    if(pars->start!=-1)
      while(first<it->second.nSites&&ppos[first]<pars->start) 
	first++;
    
    size_t last=it->second.nSites;

    if(pars->stop!=-1&&pars->stop<=ppos[last-1]){
      last=first;
      while(last<it->second.nSites&&ppos[last]<pars->stop) 
	last++;
    }

    for(size_t s=first;s<last;s++){
      fprintf(stdout,"%s\t%d",it->first,ppos[s]+1);
      for(int i=0;i<choose((int)pf->names.size(),2);i++)
	fprintf(stdout,"\t%f\t%f",ares[i][s],bres[i][s]);
      fprintf(stdout,"\n");
    }
    for(int i=0;i<choose((int)pf->names.size(),2);i++){
      delete [] ares[i];
      delete [] bres[i];
    }
    
    delete [] ppos;
    
    if(pars->chooseChr!=NULL)
      break;
  }
  delete [] ares;
  delete [] bres;
  destroy_args(pars);
  perfst_destroy(pf);
  return 0;
}

int fst_stat2(int argc,char **argv){
  int pS,pE;//physical start and end (1-based) of the window [pS,pE)
  int begI,endI;//the sites in the window are [begI,endI)
  if(argc==0){
    fprintf(stderr,"Usage:\n\trealSFS fst stats2 [options] PREFIX.fst.idx -win INT -step INT\n");
    fprintf(stderr,"Options:\n");
    fprintf(stderr,"\t-win INT\t\t(window size in bp)\n");
    fprintf(stderr,"\t-step INT\t\t(step size in bp)\n");
    fprintf(stderr,"\t-type 0\t\t\t(where the first window starts: 0 = at the first multiple of -step after the first site;\n");
    fprintf(stderr,"\t\t\t\t 1 = at the first site; 2 = at position 1)\n");
    fprintf(stderr,"\t-r chrom[:start-end]\t(use only sites in specified region)\n");
    fprintf(stderr,"Examples:\n");
    fprintf(stderr,"\t./realSFS fst stats2 pop1.pop2.fst.idx -win 50000 -step 10000\n");
    fprintf(stderr,"Notes:\n");
    fprintf(stderr,"\tWrites a line per window with the number of sites and the weighted Fst of each pair (and PBS for 3 populations).\n");
  }//no return: perfst_init gives the error and exits with 1

  char *bname = *argv;
  fprintf(stderr,"\t-> Assuming idxname:%s\n",bname);
  perfst *pf = perfst_init(bname);
  args *pars = getArgs(--argc,++argv);
  fprintf(stderr,"win:%d step:%d\n",pars->win,pars->step);
  if(pars->win<=0||pars->step<=0){
    fprintf(stderr,"\t-> fst stats2 needs -win and -step larger than 0\n");
    exit(1);
  }
  if(pars->type<0||pars->type>2){
    fprintf(stderr,"\t-> -type must be 0, 1 or 2\n");
    exit(1);
  }
  int *ppos = NULL;
  int npop = pf->names.size();
  int chs = choose(npop,2);
  // fprintf(stderr,"choose:%d \n",chs);
  double **ares = new double*[chs];
  double **bres = new double*[chs];
  double wa[chs];
  double wb[chs];
  size_t nObs =0;
 

  //print header
  fprintf(stdout,"region\tchr\tmidPos\tNsites");
  for(int c1=0;c1<npop-1;c1++)
    for(int c2=c1+1;c2<npop;c2++)
      fprintf(stdout,"\tFst%d%d",c1,c2);
  if(chs==3)
    fprintf(stdout,"\tPBS0\tPBS1\tPBS2");
  
  fprintf(stdout,"\n");


  for(myFstMap::iterator it=pf->mm.begin();it!=pf->mm.end();++it){
    if(pars->chooseChr!=NULL){
      it = pf->mm.find(pars->chooseChr);
      if(it==pf->mm.end()){
	fprintf(stderr,"\t-> Problem finding chr: \"%s\"\n",pars->chooseChr);
	exit(1);
      }
    }
    fprintf(stderr,"nSites:%lu\n",it->second.nSites);
    if(it->second.nSites==0&&pars->chooseChr!=NULL)
      break;
    else if(it->second.nSites==0&&pars->chooseChr==NULL)
      continue;
    int nSites = it->second.nSites;
    my_bgzf_seek(pf->fp,it->second.off,SEEK_SET);
    ppos = new int[nSites];
    
    my_bgzf_read(pf->fp,ppos,sizeof(int)*nSites);
    for(int i=0;i<nSites;i++)//the positions are 0-based in the file, here 1-based
      ppos[i]++;

    for(int i=0;i<chs;i++){
      ares[i] = new double[nSites];
      bres[i] = new double[nSites];
      my_bgzf_read(pf->fp,ares[i],sizeof(double)*nSites);
      my_bgzf_read(pf->fp,bres[i],sizeof(double)*nSites);
    }
    
    //the first and last position (1-based) to use, pars->start is 0-based
    int firstP = pars->start!=-1?pars->start+1:ppos[0];
    int lastP = ppos[nSites-1];
    if(pars->stop!=-1&&pars->stop<lastP)
      lastP = pars->stop;

    if(pars->type==0)
      pS = (firstP/pars->step)*pars->step +pars->step;
    else if(pars->type==1)
      pS = firstP;
    else
      pS = 1;
    pE = pS+pars->win;
    begI=endI=0;

    if(pE-1>lastP)
      fprintf(stderr,"end of dataset is before end of window: end of window:%d last position in chr:%d\n",pE-1,lastP);

    while(1){
      while(begI<nSites&&(ppos[begI]<pS||ppos[begI]<firstP))
	begI++;
      if(endI<begI)
	endI=begI;
      while(endI<nSites&&ppos[endI]<pE&&ppos[endI]<=lastP)
	endI++;

      for(int i=0;i<chs;i++)
	wa[i] = wb[i] =0.0;
      nObs=0;

      for(int s=begI;s<endI;s++){
	for(int i=0;i<chs;i++){
	  if(std::isnan(ares[i][s])||std::isnan(bres[i][s]))
	    continue;
	  wa[i] += ares[i][s];
	  wb[i] += bres[i][s];
	}
	nObs++;
      }
      if(nObs>0){
	fprintf(stdout,"(%d,%d)(%d,%d)(%d,%d)\t%s\t%d\t%d",begI,endI-1,ppos[begI],ppos[endI-1],pS,pE,it->first,pS+(pE-pS)/2,endI-begI);
	double fstW[chs];
	for(int i=0;i<chs;i++){
	  fstW[i] = wa[i]/wb[i];
	  fprintf(stdout,"\t%f",fstW[i]);
	}
	if(chs==3){
	  //if chr==3 then we have 3pops and we will also calculate pbs statistics
	  calcpbs(fstW);//<- NOTE: the pbs values will replace the fstW values
	  for(int i=0;i<3;i++)
	    fprintf(stdout,"\t%f",fstW[i]);
	}
	fprintf(stdout,"\n");
      }

      pS += pars->step;
      pE =pS+pars->win;
      //the window is [pS,pE), so the last window ends at lastP
      if(pE-1>lastP)
	break;
    }
    for(int i=0;i<chs;i++){
      delete [] ares[i];
      delete [] bres[i];
    }
    
    delete [] ppos;
    
    if(pars->chooseChr!=NULL)
      break;
  }
 
  delete [] ares;
  delete [] bres;
  destroy_args(pars);
  perfst_destroy(pf);
  return 0;
}



int fst_stat(int argc,char **argv){
  if(argc==0){
    fprintf(stderr,"Usage:\n\trealSFS fst stats [options] PREFIX.fst.idx\n");
    fprintf(stderr,"Options:\n");
    fprintf(stderr,"\t-r chrom[:start-end]\t(use only sites in specified region)\n");
    fprintf(stderr,"Notes:\n");
    fprintf(stderr,"\tWrites the unweighted and the weighted Fst of each pair of populations (and PBS for 3 populations).\n");
  }//no return: perfst_init gives the error and exits with 1

  char *bname = *argv;
  fprintf(stderr,"\t-> Assuming idxname:%s\n",bname);
  perfst *pf = perfst_init(bname);
  args *pars = getArgs(--argc,++argv);  
  int *ppos = NULL;
  int chs = choose((int)pf->names.size(),2);
  // fprintf(stderr,"choose:%d \n",chs);
  double **ares = new double*[chs];
  double **bres = new double*[chs];
  double unweight[chs];
  double wa[chs];
  double wb[chs];
  size_t nObs[chs];
  for(int i=0;i<chs;i++){
    unweight[i] = wa[i] = wb[i] =0.0;
    nObs[i] = 0;
  }
  for(myFstMap::iterator it=pf->mm.begin();it!=pf->mm.end();++it){
    if(pars->chooseChr!=NULL){
      it = pf->mm.find(pars->chooseChr);
      if(it==pf->mm.end()){
	fprintf(stderr,"\t-> Problem finding chr: \"%s\"\n",pars->chooseChr);
	exit(1);
      }
    }
    if(it->second.nSites==0)
      continue;
    my_bgzf_seek(pf->fp,it->second.off,SEEK_SET);
    ppos = new int[it->second.nSites];
    
    my_bgzf_read(pf->fp,ppos,sizeof(int)*it->second.nSites);
    for(int i=0;i<choose((int)pf->names.size(),2);i++){
      ares[i] = new double[it->second.nSites];
      bres[i] = new double[it->second.nSites];
      my_bgzf_read(pf->fp,ares[i],sizeof(double)*it->second.nSites);
      my_bgzf_read(pf->fp,bres[i],sizeof(double)*it->second.nSites);
    }
    


    size_t first=0;
    if(pars->start!=-1)
      while(first<it->second.nSites&&ppos[first]<pars->start) 
	first++;
    
    size_t last=it->second.nSites;

    if(pars->stop!=-1&&pars->stop<=ppos[last-1]){
      last=first;
      while(last<it->second.nSites&&ppos[last]<pars->stop) 
	last++;
    }

    //  fprintf(stderr,"pars->stop:%d ppos:%d first:%d last:%d\n",pars->stop,ppos[last-1],first,last);

    for(size_t s=first;s<last;s++){
#if 0
      fprintf(stdout,"%s\t%d",it->first,ppos[s]+1);
      for(int i=0;i<choose(pf->names.size(),2);i++)
	fprintf(stdout,"\t%f\t%f",ares[i][s],bres[i][s]);
      fprintf(stdout,"\n");
#endif
      for(int i=0;i<choose((int)pf->names.size(),2);i++){
	if(std::isnan(ares[i][s])||std::isnan(bres[i][s]))
	  continue;
	
	if(bres[i][s]!=0){
	  unweight[i] += ares[i][s]/bres[i][s];
	  nObs[i]++;
	}
	wa[i] += ares[i][s];
	wb[i] += bres[i][s];
      }
    }
    for(int i=0;i<choose((int)pf->names.size(),2);i++){
      delete [] ares[i];
      delete [] bres[i];
    }
    
    delete [] ppos;
    
    if(pars->chooseChr!=NULL)
      break;
  }
  double fstUW[chs];
  double fstW[chs];
  for(int i=0;i<chs;i++){
    fstUW[i] = unweight[i]/(1.0*((double)nObs[i]));
    fstW[i] = wa[i]/wb[i];
    fprintf(stderr,"\t-> FST.Unweight[nObs:%lu]:%f Fst.Weight:%f\n",nObs[i],fstUW[i],fstW[i]);
    fprintf(stdout,"%f\t%f\n",fstUW[i],fstW[i]);
  }
  if(chs==3){
    //if chr==3 then we have 3pops and we will also calculate pbs statistics
    calcpbs(fstW);//<- NOTE: the pbs values will replace the fstW values
    for(int i=0;i<3;i++)
      fprintf(stdout,"pbs.pop%d\t%f\n",i+1,fstW[i]);
  }
  delete [] ares;
  delete [] bres;
  destroy_args(pars);
  perfst_destroy(pf);
  return 0;
}

