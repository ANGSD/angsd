#pragma once
#include <vector>

//The rows of a Matrix one after the other in big chunks, instead of a new [] for every row.
//With hundreds of millions of sites this is much faster to fill and free, uses less memory
//and keeps the rows that are read after each other next to each other in memory
template <typename T>
struct RowArena
{
  std::vector<T*> chunks;
  size_t chunkLen;//values in a chunk
  size_t at;//the chunk that is filled
  size_t used;//values used in chunk at
  RowArena(size_t len):chunkLen(len),at(0),used(0){}
  ~RowArena(){
    for(size_t i=0;i<chunks.size();i++)
      delete [] chunks[i];
  }
  //room for len values, the row is only kept after keep(len)
  T *room(size_t len){
    if(chunks.empty()||used+len>chunkLen){
      if(!chunks.empty())
        at++;
      used = 0;
      if(at==chunks.size())
        chunks.push_back(new T[chunkLen>len?chunkLen:len]);
    }
    return chunks[at]+used;
  }
  void keep(size_t len){
    used += len;
  }
  //the rows are not used anymore, the chunks are used again for the next rows
  void reset(){
    at = 0;
    used = 0;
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
