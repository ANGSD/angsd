#include <pthread.h>
#include <algorithm>
#include "realSFS_args.h"
#include "realSFS_dadi.h"
#include "realSFS_shared.h"
#include <htslib/faidx.h>
#include "misc.h"
extern int howOften;
#include "multisafreader.hpp"


faidx_t *fai_ref=NULL;
faidx_t *fai_anc=NULL;
char *ref=NULL;
char *anc=NULL;
int ref_l=0;
int anc_l=0;

int whichmax(double *ary,int len){
  ASSERT(len>0);
  int mmax = 0;
  for(int i=1;i<len;i++)
    if(ary[i]>ary[mmax])
      mmax=i;
  return mmax;
}


//the base before, at and after center (0-based), N outside the sequence
void printFastaFlank(FILE *fp,char *fasta,int fasta_l,int center){
  for(int i=center-1;i<=center+1;i++)
    fprintf(fp,"%c",(fasta&&i>=0&&i<fasta_l)?fasta[i]:'N');
  fprintf(fp,"\t");
}

template <typename T>
void print_dadi(std::vector<double *> &priors,std::vector<Matrix<T> *> &gls,int *posiToPrint,char *curChr){
  fprintf(stderr,"[%s]:\n",__func__);
  int nsites = gls[0]->x;
  if(nsites==0)
    return;

  int npop = priors.size();
  if(ref&&posiToPrint[gls[0]->x-1]>ref_l-1){
    fprintf(stderr,"\t-> Position %d on chromosome %s is after the end of the -ref fasta (length %d)\n",posiToPrint[gls[0]->x-1]+1,curChr,ref_l);
    exit(1);
  }
  if(anc&&posiToPrint[gls[0]->x-1]>anc_l-1){
    fprintf(stderr,"\t-> Position %d on chromosome %s is after the end of the -anc fasta (length %d)\n",posiToPrint[gls[0]->x-1]+1,curChr,anc_l);
    exit(1);
  }

  for(int s=0;s<nsites;s++){//sites
    //sites where all populations have 0 or all have nChr derived alleles are not variable
    int allzero=1,allfixed=1;
    int counts[npop];
    double prop[npop];
    for(int p=0;p<npop;p++){//populations
      int ndim = gls[p]->y;
      double tmp[ndim];
      for(int i=0;i<ndim;i++)//gls->mat is float lets pluginto double
	tmp[i] = 0;
      double *prior = priors[p];
      int k = gls[p]->mat[s][0];
      for(int i=0;i<gls[p]->mat[s][1];i++) //categories
	tmp[k++] = gls[p]->mat[s][2+i];
      for(int i=0;i<ndim;i++)
	tmp[i] *= prior[i];
      normalize(tmp,ndim);
      counts[p] = whichmax(tmp,ndim);
      if(counts[p]!=0)
	allzero=0;
      if(counts[p]!=ndim-1)
	allfixed=0;
      prop[p] = tmp[counts[p]];
    }
    if(!allzero&&!allfixed){
      printFastaFlank(stdout,ref,ref_l,posiToPrint[s]);
      printFastaFlank(stdout,anc,anc_l,posiToPrint[s]);
      fprintf(stdout,"%s\t%d",curChr,posiToPrint[s]+1);
      for(int i=0;i<npop;i++)
	fprintf(stdout,"\t%d\t%f",counts[i],prop[i]);
      fprintf(stdout,"\n");
    }
  }


}


template <typename T>
int main_dadi(int argc, char** argv){
  if(argc==0){
    fprintf(stderr,"Usage:\n\trealSFS dadi [options] pop1.saf.idx [pop2.saf.idx ...] -sfs pop1.sfs [-sfs pop2.sfs ...]\n");
    fprintf(stderr,"Options:\n");
    fprintf(stderr,"\t-sfs FILE\t\t(the 1d SFS of each population, used as prior, in the same order as the saf files)\n");
    fprintf(stderr,"\t-ref FILE\t\t(reference fasta, its bases around each site are written; N without -ref)\n");
    fprintf(stderr,"\t-anc FILE\t\t(ancestral fasta, its bases around each site are written; N without -anc)\n");
    fprintf(stderr,"\t-r chrom[:start-end]\t(use only sites in specified region)\n");
    fprintf(stderr,"\t-sites FILE\t\t(use only these sites, see 'realSFS')\n");
    fprintf(stderr,"Examples:\n");
    fprintf(stderr,"\t./realSFS dadi p1.saf.idx p2.saf.idx -sfs p1.sfs -sfs p2.sfs -ref hg19NoChr.fa -anc hg19ancNoChr.fa.gz\n");
    fprintf(stderr,"Notes:\n");
    fprintf(stderr,"\tWrites a line per site: the 3 reference bases and the 3 ancestral bases around the site, chr, pos, and for each\n");
    fprintf(stderr,"\tpopulation the most likely derived allele count and its posterior probability (empirical Bayes with the -sfs prior).\n");
    fprintf(stderr,"\tSites where all populations have count 0, or all are fixed, are not written.\n");
    return 0;
  }
  args *arg = getArgs(argc,argv);
  std::vector<persaf *> &saf =arg->saf;
  if(saf.size()==0){
    fprintf(stderr,"\t-> Must supply at least one saf.idx file\n");
    exit(1);
  }
  if(saf.size()==1)
    saf[0]->kind = 2;
  for(int i=0;i<saf.size();i++)
    ASSERT(saf[i]->pos!=NULL&&saf[i]->saf!=NULL);
  if(saf.size()!=arg->sfsfname.size()){
    fprintf(stderr,"\t-> Must supply a perpopulation prior (-sfs) for each population\n");
    exit(1);
  }
  size_t nSites = arg->nSites;
  if(nSites == 0){//if no -nSites is specified
    nSites=calc_nsites(saf,arg);
  }
  if(fsizes<T>(saf,nSites)>getTotalSystemMemory())
    fprintf(stderr,"\t-> Looks like you will allocate too much memory, consider starting the program with a lower -nSites argument\n"); 
    
  fprintf(stderr,"\t-> nSites: %lu\n",nSites);
  float bytes_req_megs =(float) fsizes<T>(saf,nSites)/1024/1024;
  float mem_avail_megs =(float) getTotalSystemMemory()/1024/1024;//in percentile
  //fprintf(stderr,"en:%zu to:%f\n",bytes_req_megs,mem_avail_megs);
  fprintf(stderr,"\t-> The choice of -nSites will require atleast: %f megabyte memory, that is at least: %.2f%% of total memory\n",bytes_req_megs,bytes_req_megs*100/mem_avail_megs);

  std::vector<Matrix<T> *> gls;
  std::vector<double *> priors;
  for(int i=0;i<saf.size();i++){
    gls.push_back(alloc<T>(nSites,saf[i]->nChr+1));
    double *prior = new double[saf[i]->nChr+1];
    readSFS(arg->sfsfname[i],saf[i]->nChr+1,prior);
    priors.push_back(prior);
  }
  if(arg->ref&&(fai_ref=fai_load(arg->ref))==NULL){
    fprintf(stderr,"\t-> Problem opening -ref fasta: %s\n",arg->ref);
    exit(1);
  }
  if(arg->anc&&(fai_anc=fai_load(arg->anc))==NULL){
    fprintf(stderr,"\t-> Problem opening -anc fasta: %s\n",arg->anc);
    exit(1);
  }

  
  int *posiToPrint = new int[nSites];
  //temp used for checking pos are in sync
  setGloc(saf,nSites);
  char *lastchr=NULL;
  while(1) {
    static char *curChr=NULL;
    int ret=readdata(saf,gls,nSites,arg->chooseChr,arg->start,arg->stop,posiToPrint,&curChr,arg->fl,1,0);//read nsites from data
    if(ret==-3&&gls[0]->x==0&&curChr==NULL&&arg->chooseChr==NULL)//no chromosomes (a saf file with 0 sites)
      break;
    //    int b=0;  

    char *thisChr=arg->chooseChr?arg->chooseChr:curChr;
    //    fprintf(stderr,"lastchr:%p curChr:%p\n",lastchr,thisChr);
    if(lastchr==NULL||strcmp(lastchr,thisChr)!=0){
      //cleanup first
      free(ref);ref=NULL;ref_l=0;
      free(anc);anc=NULL;anc_l=0;
      //then load;
      if(fai_ref&&(ref=faidx_fetch_seq(fai_ref, thisChr, 0, 0x7fffffff, &ref_l))==NULL){
	fprintf(stderr,"\t-> Problem reading chromosome %s from the -ref fasta\n",thisChr);
	exit(1);
      }
      if(fai_anc&&(anc=faidx_fetch_seq(fai_anc, thisChr, 0, 0x7fffffff, &anc_l))==NULL){
	fprintf(stderr,"\t-> Problem reading chromosome %s from the -anc fasta\n",thisChr);
	exit(1);
      }
      free(lastchr);lastchr=NULL;
      lastchr=strdup(thisChr);
    }
    if(gls[0]->x>0)
      print_dadi(priors,gls,posiToPrint,thisChr);
    if(ret==-3&&gls[0]->x==0){//no more data in files or in chr, eith way we break;g
      //fprintf(stderr,"breaking\n");
      break;
    }
    for(int i=0;i<gls.size();i++)
      gls[i]->x =0;
    
    if(ret==-2&&arg->chooseChr!=NULL)
      break;
    if(arg->onlyOnce)
      break;
  }
  delete [] posiToPrint;
  free(lastchr);lastchr=NULL;
  delGloc(saf,nSites);
  destroy(gls,nSites);
  destroy_args(arg);
  for(int i=0;i<priors.size();i++)
    delete [] priors[i];
  fprintf(stderr,"\n\t-> NB NB output is no longer log probs of the frequency spectrum!\n");
  fprintf(stderr,"\t-> Output is now simply the expected values! \n");
  fprintf(stderr,"\t-> You can convert to the old format simply with log(norm(x))\n");
  return 0;
}

template int main_dadi<float>(int ,char**);
