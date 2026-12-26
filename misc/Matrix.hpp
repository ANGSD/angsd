#pragma once
#include <vector>

#define CHUNKLEN (16<<20)//values in a chunk of rows (64 MB of floats)

template <typename T>
struct Matrix
{
  size_t x;
  size_t y;
  T** mat;
  T* buffer;
  std::vector<T*> *chunks;//NULL: every row is its own new []. Else the rows are one after the other in these chunks
  size_t chunkAt;//the chunk that is filled
  size_t chunkUsed;//the values used in it
};

template <typename T>
void destroy(Matrix<T> *ret, size_t x)
{
  if (ret)
  {
    if (ret->mat)
    {
      for(size_t i=0; ret->chunks==NULL&&i<x; i++)
        if (ret->mat[i])
          delete [] ret->mat[i];
      delete [] ret->mat;
    }
    if (ret->chunks)
    {
      for(size_t i=0; i<ret->chunks->size(); i++)
        delete [] (*ret->chunks)[i];
      delete ret->chunks;
    }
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
  ret->chunks = NULL;//every row is its own new [], main_opt puts them in chunks
  ret->chunkAt = 0;
  ret->chunkUsed = 0;
  ret->x = 0;
  return ret;
};

//room for the longest row (y+2 values) after the rows that are kept
template <typename T>
T *row_room(Matrix<T> *m)
{
  if(m->chunks->empty() || m->chunkUsed+m->y+2 > CHUNKLEN){
    if(!m->chunks->empty())
      m->chunkAt++;
    m->chunkUsed = 0;
    if(m->chunkAt==m->chunks->size())
      m->chunks->push_back(new T[CHUNKLEN]);
  }
  return (*m->chunks)[m->chunkAt]+m->chunkUsed;
}

//the row that was just read is kept, it has len values
template <typename T>
void row_keep(Matrix<T> *m, size_t len)
{
  m->chunkUsed += len+2;
}

template <typename T>
void destroy(std::vector< Matrix<T> * > &gls,size_t x)
{
  for(size_t i=0; i<gls.size(); i++)
    destroy(gls[i], x);
};
