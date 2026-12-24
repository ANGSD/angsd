#pragma once
#include <vector>

//The rows of a Matrix one after the other in big chunks, instead of a new [] for every row.
//With hundreds of millions of sites this is much faster to fill and free, uses less memory
//and keeps the rows that are read after each other next to each other in memory.
//With nLanes>1 (window EM) every row goes into one of nLanes lanes (the blocks of window EM),
//each with its own chunks: of each nLanes rows that follow each other every lane gets one, in
//a random order that only depends on seed and the index of the row, so the rows of a site
//go into the same lane for all the populations. The pointer to row i is then not put in
//mat[i] but in mat[slot(i)]: lane l has the slots [l*cap,(l+1)*cap) (cap from setCap, mat must
//have room for nLanes*cap pointers), so the rows of a lane are a range of mat
template <typename T>
struct RowArena
{
  struct Lane{
    std::vector<T*> chunks;
    size_t at;//the chunk that is filled
    size_t used;//values used in chunk at
    Lane():at(0),used(0){}
  };
  std::vector<Lane> lanes;
  size_t chunkLen;//values in a chunk
  unsigned long seed;
  size_t group;//perm is for the rows [groupStart,groupStart+nLanes), groupStart = group*nLanes
  size_t groupStart;
  std::vector<int> perm;//the lane of each of these rows
  int last;//the lane of the last room()
  size_t cap;//slots in mat for each lane
  RowArena(size_t len,int nLanes=1,unsigned long sd=0):lanes(nLanes),chunkLen(len),seed(sd),group((size_t)-1),groupStart(0),last(0),cap(0){}
  ~RowArena(){
    for(size_t l=0;l<lanes.size();l++)
      for(size_t i=0;i<lanes[l].chunks.size();i++)
        delete [] lanes[l].chunks[i];
  }
  int nLanes(){
    return lanes.size();
  }
  //splitmix64
  static unsigned long mix(unsigned long &x){
    unsigned long z = (x += 0x9E3779B97F4A7C15UL);
    z = (z^(z>>30))*0xBF58476D1CE4E5B9UL;
    z = (z^(z>>27))*0x94D049BB133111EBUL;
    return z^(z>>31);
  }
  //the lane of row i. The rows are read in order, so the group of the last row is kept and
  //there is only a division for a new group
  int lane(size_t i){
    if(lanes.size()==1)
      return 0;
    size_t nL = lanes.size();
    if(group==(size_t)-1||i<groupStart||i-groupStart>=nL){
      group = i/nL;
      groupStart = group*nL;
      perm.resize(nL);
      for(size_t k=0;k<nL;k++)
        perm[k] = k;
      //Fisher-Yates, a random number in [0,k] from the high bits of mix(x)*(k+1)
      unsigned long x = seed^(group*0xD1B54A32D192ED03UL);
      for(size_t k=nL-1;k>0;k--)
        std::swap(perm[k],perm[(size_t)(((unsigned __int128)mix(x)*(k+1))>>64)]);
    }
    return perm[i-groupStart];
  }
  //room in mat for nRows rows: the number of pointers mat needs
  size_t setCap(size_t nRows){
    cap = (nRows+lanes.size()-1)/lanes.size();
    return cap*lanes.size();
  }
  //where in mat the pointer to row i is
  size_t slot(size_t i){
    if(lanes.size()==1)
      return i;
    int l = lane(i);//sets group
    return l*cap+group;
  }
  //the ranges of mat with the first x rows: one for each lane that has rows (for one lane [0,x))
  void ranges(size_t x,std::vector<size_t> &from,std::vector<size_t> &to){
    from.clear();
    to.clear();
    if(lanes.size()==1){
      from.push_back(0);
      to.push_back(x);
      return;
    }
    //every lane has one row of each whole group of nLanes rows, and the first rem rows of the
    //last group are in their own lanes
    size_t nL = lanes.size();
    std::vector<size_t> n(nL,x/nL);
    for(size_t i=x/nL*nL;i<x;i++)
      n[lane(i)]++;
    for(size_t l=0;l<nL;l++)
      if(n[l]>0){
        from.push_back(l*cap);
        to.push_back(l*cap+n[l]);
      }
  }
  //room for len values for row i, the row is only kept after keep(len)
  T *room(size_t len,size_t i){
    last = lane(i);
    Lane &L = lanes[last];
    if(L.chunks.empty()||L.used+len>chunkLen){
      if(!L.chunks.empty())
        L.at++;
      L.used = 0;
      if(L.at==L.chunks.size())
        L.chunks.push_back(new T[chunkLen>len?chunkLen:len]);
    }
    return L.chunks[L.at]+L.used;
  }
  void keep(size_t len){
    lanes[last].used += len;
  }
  //the rows are not used anymore, the chunks are used again for the next rows
  void reset(){
    for(size_t l=0;l<lanes.size();l++)
      lanes[l].at = lanes[l].used = 0;
  }
};

template <typename T>
struct Matrix
{
  size_t x;
  size_t y;
  T** mat;
  T* buffer;
  RowArena<T> *arena;//NULL: every row is its own new [], else the rows are in the arena
};

template <typename T>
void destroy(Matrix<T> *ret, size_t x)
{
  if (ret)
  {
    if (ret->mat)
    {
      for(size_t i=0; ret->arena==NULL&&i<x; i++)
        if (ret->mat[i])
          delete [] ret->mat[i];
      delete [] ret->mat;
    }
    delete ret->arena;
    if (ret->buffer)
      delete [] ret->buffer;
    delete ret;
  }
};

template <typename T>
void matrix_print(Matrix<T> *gls)
{
  for(size_t s=0;s<gls->x;s++)
  {
    int j = 0;
    for(size_t i=0; i<gls->mat[s][0]; i++)
      fprintf(stderr,"\t%f",0.);
    for(size_t i=0; i<gls->mat[s][1]; i++)
      fprintf(stderr,"\t%f",gls->mat[s][2+i]);
    for(size_t i=gls->y; i>gls->mat[s][0]+gls->mat[s][1]; i--)
      fprintf(stderr,"\t%f",0.);
    fprintf(stderr,"\n");
  }
}

template <typename T>
Matrix<T> *alloc(size_t x, size_t y){
  Matrix<T> *ret = new Matrix<T>;
  ret->x = x;
  ret->y = y;
  ret->mat = new T*[ret->x];
  memset(ret->mat,0,sizeof(T*)*ret->x);
  ret->buffer = new T[ret->y];
  ret->arena = NULL;
  ret->x = 0;
  return ret;
};

template <typename T>
void destroy(std::vector< Matrix<T> * > &gls,size_t x)
{
  for(size_t i=0; i<gls.size(); i++)
    destroy(gls[i], x);
};
