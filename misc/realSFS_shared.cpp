#include "realSFS_shared.h"
#include "misc.h"
int **posiG  = NULL;

//unthreaded
//this will populate the keep vector by
// 1) set the chooseChr and populate toKeep
// 2) find over lap between different positions
// this is run once for each chromsome

int set_intersect_pos(std::vector<persaf *> &saf,char *chooseChr,int start,int stop,char **curChr,filt *fl,int from_fst_context){
  //fprintf(stderr,"[%s] chooseChr:%s, start:%d stop:%d\n",__FUNCTION__,chooseChr,start,stop );

  if(0&&saf.size()==1&&chooseChr==NULL){//use entire genome, then don't do any strange filtering
    //fprintf(stderr,"herer\n");
    return 0 ;
  }
  /*
    What happens here? very good question

   */
  static int firstTime =1;
  static myMap::iterator it_outer=saf[0]->mm.begin();
  //if the caller gives the chromosome (-r, or fst index which loops over the chromosomes itself)
  //we must not go on to another chromosome when this one has no data (no -sites on it, missing in a pop)
  //but read nothing, like killbreak below. readdata then returns -3 in fst index and -2 (done) otherwise
  char *givenChr = chooseChr;
  keep<char> *hit =NULL;
 aGotoHereIsTheEasiest:
  if(hit){
    keep_destroy(hit);
    hit = NULL;
  }
  if(givenChr&&chooseChr==NULL){
    fprintf(stderr,"\t-> No data for chr: \'%s\' (no -sites on it, not in all saf files or no shared sites) will skip it\n",givenChr);
    for(int i=0;i<saf.size();i++)
      saf[i]->dontRead =1;
    return 0;
  }
  if(chooseChr==NULL){
    //a saf file without chromosomes (0 sites) has no data, this is also the end of the data
    if(saf[0]->mm.empty()){
      for(int i=0;i<saf.size();i++)
	saf[i]->dontRead =1;
      return -3;
    }
    //when we are done, a pop can still be set to a chromosome we skipped (no -sites on it), don't read it
    if(it_outer==saf[0]->mm.end()){//if we are done
      for(int i=0;i<saf.size();i++)
	saf[i]->dontRead =1;
      return -2;
    }else if(firstTime==0){
      it_outer++;
      if(it_outer==saf[0]->mm.end()){
	//	fprintf(stderr,"done reading will exit \n");
	for(int i=0;i<saf.size();i++)
	  saf[i]->dontRead =1;
	return -3;
      }
    }else
      firstTime =0;
    chooseChr = it_outer->first;
    if(curChr)
      *curChr=it_outer->first;
    fprintf(stderr,"\t-> Is in multi sfs, will now read data from chr:%s\n",chooseChr);
  }
  fprintf(stderr,"\t-> hello Im the master merge part of realSFS. and I'll now do a tripple bypass to find intersect \n");
  fprintf(stderr,"\t-> 1) Will set iter according to chooseChr and start and stop, and possibly using -sites\n");
  ASSERT(chooseChr!=NULL);
  //check that chooseChr exists in all pops.
  for(int j=0;j<saf.size();j++){
    myMap::iterator it = saf[j]->mm.find(chooseChr);
    if(it==saf[j]->mm.end()){
      fprintf(stderr,"\t-> Chromosome: \'%s\' does not exists in population: %s will skip it\n",chooseChr,saf[j]->fname);
      //fprintf(stderr,"asdf: %s\n",it_outer->first);
      chooseChr=NULL;
      goto aGotoHereIsTheEasiest;
    }
  }

  //hit will contain the depth across different populations
  hit =keep_alloc<char>();//
  
  //this loop will populate a 'hit' array containing the effective (differnt pops) depth
  //if we only have one population, then just return after iter_init
  int killbreak =0;
  for(int i=0;i<saf.size();i++) {
    myMap::iterator it = iter_init(saf[i],chooseChr,start,stop);
    if(fl!=NULL&&i==0){
      filt_readSites(fl,chooseChr,saf[0]->ppos[it->second.nSites-1]);
      if(fl!=NULL&&fl->keeps==NULL){
        chooseChr=NULL;
        goto aGotoHereIsTheEasiest;
      }
    }

    //    fprintf(stderr,"ASDFASDF:%p\n",saf[i]->ppos);
    //    ASSERT(it!=saf[i]->mm.end());  
    if(it==saf[i]->mm.end()){
      killbreak =1;
      break;
    }
    if(saf.size()==1 &&fl==NULL){
      keep_destroy(hit);
      return 0;
    }if(saf[i]->ppos[it->second.nSites-1] >= hit->m)
    realloc(hit,saf[i]->ppos[it->second.nSites-1]+1);
    ASSERT(hit->m>0);
    for(size_t j=saf[i]->toKeep->first;j<=saf[i]->toKeep->last;j++){
      if(j>saf[i]->toKeep->first&&saf[i]->ppos[j] <= saf[i]->ppos[j-1]){
        fprintf(stderr,"\t-> Potential big problem, ordering of positions indicates that sites has not been sorted ? \n");
        fprintf(stderr,"\t-> chromoname: \'%s\' pos[%lu]:%d vs pos[%lu-1]:%d\n",chooseChr,j,saf[i]->ppos[j],j,saf[i]->ppos[j-1]);
        fprintf(stderr,"\t-> Consider running ./realSFS check your.saf.idx for each pop\n");
      }
      //      fprintf(stderr,"fl:%p fl->keeps:%p\n",fl,fl!=NULL?fl->keeps:NULL);
      if(i==0&&fl!=NULL&&fl->keeps!=NULL){//we only check for -sites for the first saf.

        if( saf[i]->toKeep->d[j] && fl->keeps[saf[i]->ppos[j]])
          hit->d[saf[i]->ppos[j]]++;
      }else if(saf[i]->toKeep->d[j])
        hit->d[saf[i]->ppos[j]]++;
    }
  }

  if(killbreak){
    for(int i=0;i<saf.size();i++)
      saf[i]->dontRead =1;
    keep_destroy(hit);
    return 0;
  }
#if 0
  //  keep_info(hit,stderr,0,saf.size());
  for(int i=0;1&i<hit->m;i++)
    if(hit->d[i]==saf.size())
      fprintf(stdout,"%d\n",i+1);
  exit(0);
#endif
  //hit now contains the genomic position (that is the index).

  //let us now modify the the persaf toKeep char vector
  int tsk[saf.size()];
  int hasdata =0;
  for(int i=0;i<saf.size();i++) {
    tsk[i] =0;
    for(int j=0;j<=saf[i]->toKeep->last;j++)
      if(hit->d[saf[i]->ppos[j]]!=saf.size())
	saf[i]->toKeep->d[j] =0;
      else
	tsk[i]++;
    fprintf(stderr,"\t-> Sites to keep[%s] from pop%d:\t%d\n",chooseChr,i,tsk[i]);
    hasdata +=tsk[i];
    if(i>0)
      ASSERT(tsk[i]==tsk[i-1]);
#if 0
    keep_info(saf[i]->toKeep,stderr,0,1);
    //print out overlapping positions for all pops
    for(int j=0;j<saf[i]->toKeep->last;j++){
      if(hit->d[saf[i]->ppos[j]]==saf.size())
	fprintf(stdout,"saf%d\t%d\n",i,j);
    }
#endif
  }
  if(hasdata==0){
    fprintf(stderr,"\t-> There is no data for this chr/scaffold lets skip\n");
    if(from_fst_context==1){
      keep_destroy(hit);
      return 0;
    }
    chooseChr=NULL;
    goto aGotoHereIsTheEasiest;
  }
  keep_destroy(hit);
  return 1;
}

size_t parspace(std::vector<persaf *> &saf){
  size_t ndim = 1;
  for(int i=0;i<saf.size();i++){
    ndim *= saf[i]->nChr+1;
    fprintf(stderr,"\t-> dim(%s):%lu\n",saf[i]->fname,saf[i]->nChr+1);
  }
  fprintf(stderr,"\t-> Dimension of parameter space: %lu\n",ndim);
  return ndim;
}

void setGloc(std::vector<persaf *> &saf,size_t nSites){
#if 1
  posiG = new int*[saf.size()];
  for(int i=0;i<saf.size();i++)
    posiG[i] = new int[nSites];
#endif
}

void delGloc(std::vector<persaf *> &saf,size_t nSites){
  for(int i=0;i<saf.size();i++)
    delete [] posiG[i];
  delete [] posiG;
}

size_t helper(persaf * pp,char *chr){
  if(chr==NULL)
    return pp->nSites;
  myMap::iterator it=pp->mm.find(chr);
  if(it==pp->mm.end()){
    fprintf(stderr,"\t-> Problem finding chromosome: %s\n",chr);
    exit(1);
  }
  return it->second.nSites;
}

/*
  returns the maxnumber of sites across all samples
 */
size_t calc_nsites(std::vector<persaf *> &pp,args *ar){
  size_t res = helper(pp[0],ar->chooseChr);
  for(int i=1;i<pp.size();i++)
    if(helper(pp[i],ar->chooseChr) > res)
      res = helper(pp[i],ar->chooseChr);
  //a region can't have more sites than its length, nor more than the chromosome
  if(ar->start!=-1 &&ar->stop!=-1 && (size_t)(ar->stop-ar->start)<res)
    res = ar->stop-ar->start;
  return res;
}

//just approximate
template <typename T>
size_t fsizes_v2(std::vector<persaf *> &pp, size_t nSites){
  size_t res = 0;
  for(int i=0;i<pp.size();i++){
    res += nSites*(pp[i]->nChr+1)*sizeof(T)+nSites*sizeof( T*);
  }
  return res;
}

//this is abit stupid, but we calculate the average nr of bins persite and multiply with nSites
template <typename T>
size_t fsizes_v3(std::vector<persaf *> &pp, size_t nSites){
  size_t res = 0;
  for(int i=0;i<pp.size();i++){
    double avgPerSite = (pp[i]->sumBand+2*pp[i]->nSites)/((double) pp[i]->nSites);
    res += nSites*avgPerSite*sizeof(T)+nSites*sizeof( T*)+nSites*sizeof(int);
    //     the safllhs                 the safllhs[]      the positions                        
  }
  return res;
}
template <typename T>
size_t fsizes(std::vector<persaf *> &pp, size_t nSites){
  if(pp[0]->version==2)
    return fsizes_v2<T>(pp,nSites);
  if(pp[0]->version==3)
    return fsizes_v3<T>(pp,nSites);
  ASSERT(0!=0);
  return 0;
}

template size_t fsizes<float>(std::vector<persaf *> &pp, size_t nSites);

/*
  over elaborate function to read a sfs. Assumption is that input file contains the expected values.
  output is plugged into ret
 */

void readSFS(const char*fname,size_t hint,double *ret){
  fprintf(stderr,"\t-> Reading: %s assuming counts (will normalize to probs internally)\n",fname);
  FILE *fp = NULL;
  if(((fp=fopen(fname,"r")))==NULL){
    fprintf(stderr,"\t-> Problems opening file: \'%s\'\n",fname);
    exit(1);
  }
  size_t len = fsize(fname);
  char *buf = new char[len+1];
  if(len!=fread(buf,sizeof(char),len,fp)){
    fprintf(stderr,"\t-> Problems reading file: \'%s\'\n",fname);
    exit(1);
  }
  buf[len]='\0';
  std::vector<double> res;
  //count the lines with values, realSFS writes one sfs per line
  size_t nLines = 0;
  char *saveLine = NULL;
  for(char *line=strtok_r(buf,"\n",&saveLine);line;line=strtok_r(NULL,"\n",&saveLine)){
    char *saveTok = NULL;
    size_t before = res.size();
    for(char *tok=strtok_r(line,"\t\r ",&saveTok);tok;tok=strtok_r(NULL,"\t\r ",&saveTok))
      res.push_back(atof(tok));
    if(res.size()>before)
      nLines++;
  }
  delete [] buf;
  if(res.size()==0){
    fprintf(stderr,"\t-> File: \'%s\' looks empty\n",fname);
    exit(1);
  }
  if(hint!=res.size()){
    if(nLines>1&&res.size()==nLines*hint){
      fprintf(stderr,"\t-> \'%s\' has %lu lines with %lu values, but must contain a single sfs\n",fname,nLines,hint);
      fprintf(stderr,"\t-> realSFS writes one sfs per line with -nSites (one for each block of sites) and with -bootstrap\n");
      fprintf(stderr,"\t-> With -nSites, sum the lines into one sfs, e.g.:\n");
      fprintf(stderr,"\t-> awk '{for(i=1;i<=NF;i++)s[i]+=$i}END{for(i=1;i<=NF;i++)printf \"%%f \",s[i];print \"\"}' %s >sum.sfs\n",fname);
    }else
      fprintf(stderr,"\t-> \'%s\' has %lu values, but the sfs for these saf files has %lu values\n",fname,res.size(),hint);
    exit(1);
  }
  for(size_t i=0;i<res.size();i++){
      ret[i] = res[i];
      //      fprintf(stderr,"i=%lu %f\n",i,ret[i]);
  }
  normalize(ret,(int)res.size());
  for(int i=0;0&&i<res.size();i++)
    ret[i] = log(ret[i]);
  fclose(fp);
}


