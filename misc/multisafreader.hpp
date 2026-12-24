#pragma once
#include "realSFS_shared.h"
#include "Matrix.hpp"

static size_t nverbose = 2000;


template<typename T>
void readGL(persaf *fp, size_t nSites, size_t dim, Matrix<T> *ret, int *pp, int scale2norm)
{
  ret->y=dim;
  size_t i;
  if(ret->arena&&ret->x==0)
    ret->arena->reset();
  for(i=ret->x; SIG_COND&&i<nSites; i++)
  {
    if(i>0 && (i%howOften)==0)
      fprintf(stderr,"\r\t-> Has read %f million sites      ", i/1e6);
    int pos;
    size_t at = i;//where in mat the row is
    if(ret->arena){
      //iter_read reuses a row when the band fits in its length (row[1]): room for the longest band
      at = ret->arena->slot(i);
      ret->mat[at] = ret->arena->room(dim+2,i);
      ret->mat[at][1] = dim;
    }
    size_t bytes_read = iter_read(fp, ret->mat[at], ret->buffer, &pos);
    if(ret->arena&&bytes_read!=0)
      ret->arena->keep(2+(size_t)ret->mat[at][1]);
    if(pp!=NULL)
      pp[i] = pos;
    if(bytes_read!=0 && bytes_read < sizeof(T)*ret->mat[at][1])
    {
      fprintf(stderr,"\t-> Problem reading chunk from file, please check nChr is correct, will exit \n");
      exit(1);
    }
    if(bytes_read==0)
      break;
    for(size_t j=0;scale2norm&&j<ret->mat[at][1];j++)
      ret->mat[at][2+j] = exp(ret->mat[at][2+j]);
  }
  ret->x=i;
  if(SIG_COND==0){
    fprintf(stderr,"\t-> Interrupted while reading the saf files, will exit\n");
    exit(1);
  }
}

//returns the number of sites read
template<typename T>
size_t readGLS(std::vector<persaf *> &adolf,size_t nSites,std::vector< Matrix<T> *> &ret,int **posi,int scale2norm)
{
  size_t pre=ret[0]->x;
  for(int i=0;i<adolf.size();i++){
    readGL(adolf[i],nSites,adolf[i]->nChr+1,ret[i],posi!=NULL?posi[i]:NULL,scale2norm);
    //fprintf(stderr,"adolf:%d\t%lu posi:%d tak:%d\n",i,ret[i]->x,posi[i][0],tak);
  }
     
  return ret[0]->x-pre;
}

template <typename T>
int readdata(std::vector<persaf *> &saf,
             std::vector<Matrix<T> *> &gls,
             size_t nSites,
             char *chooseChr,
             int start,
             int stop, 
             int *pp,
             char **curChr,
             filt *fl,
             int scale2norm,int from_fst_context)
{
  static size_t lastread=0;
  extern int ** posiG;
  //  fprintf(stderr,"[%s] nSites:%d lastread:%d\n",__FUNCTION__,nSites,lastread);
  if(lastread==0 ){
    if(nverbose>0){
      fprintf(stderr,"\t-> Done reading data from chromosome will prepare next chromosome\n");
      nverbose--;
      if(nverbose==0)
	fprintf(stderr,"\t-> Program has observed more than 1000 different scaffolds and information regarding new scaffolds will be silenced\n");
    }
    int ret = set_intersect_pos(saf,chooseChr,start,stop,curChr,fl,from_fst_context);
    if(ret==0&&from_fst_context==1)
      return -3;
    //    fprintf(stderr,"[%s] ret:%d\n",__FUNCTION__,ret);
    //    exit(0);
    if(ret==-3)
      return -3;
  }

  lastread=readGLS(saf,nSites,gls,posiG,scale2norm);
  if(saf.size()>1&&lastread!=0)
    for(int i=1;i<saf.size();i++){
      if(memcmp(posiG[0],posiG[i],gls[0]->x*sizeof(int))!=0){
        fprintf(stderr,"SAF file is out of sync contact developer\n");
        for(int s=0;s<gls[0]->x;s++){
          //	  fprintf(stderr,"s:%d\n",s);
          if(posiG[0][s]!=posiG[i][s]){
            fprintf(stderr,"Mismatch at s:%d which is i=0 vs i=%d with pos1:%d pos2:%d\n",s,i,posiG[0][s],posiG[i][s]);
            exit(1);
          }
        }
      }
    }
  //  fprintf(stderr,"Done checking\n");

  if(lastread==0)
    if(nverbose>0){
      fprintf(stderr,"\t-> Only read nSites: %lu will therefore prepare next chromosome (or exit)\n",gls[0]->x);
      nverbose--;
      if(nverbose==0)
	fprintf(stderr,"\t-> Program has observed more than 1000 different scaffolds and information regarding new scaffolds will be silenced\n");
    }
  //fprintf(stderr,"readdata lastread:%d\n\n",lastread);
  // exit(0);
  if(pp!=NULL)
    for(int i=0;i<gls[0]->x;i++)
      pp[i] = posiG[0][i];
  if(chooseChr!=NULL&&lastread==0){
    //fprintf(stderr,"return -2\n");
    return -2;
  }
  else if(chooseChr==NULL &&lastread==0 )
    return -2;
  else
    return 1;
}
