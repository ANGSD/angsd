#pragma once
#include <vector>
#include <cmath>
#include <cstring>

#define CHUNKLEN (16<<20)//values in a chunk of rows (64 MB of floats)
#define BLOCKCHUNKLEN (1<<20)//values in a chunk of the rows of a block of window EM (4 MB of floats)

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
  size_t chunkLen;//values in a chunk
  size_t matLen;//room in mat
  //window EM: NULL, or a Matrix for each of nBlocks blocks. readGL puts site i in the Matrix of
  //block site_block(seed,i,nBlocks), and mat of this Matrix is not used
  Matrix<T> **blocks;
  int nBlocks;
  unsigned long seed;
};

template <typename T>
void destroy(Matrix<T> *ret, size_t x)
{
  if (ret)
  {
    if (ret->blocks)
    {
      for(int b=0; b<ret->nBlocks; b++)
        destroy(ret->blocks[b], ret->blocks[b]->x);
      delete [] ret->blocks;
    }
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
  ret->chunkLen = CHUNKLEN;
  ret->matLen = ret->x;
  ret->blocks = NULL;
  ret->nBlocks = 0;
  ret->seed = 0;
  ret->x = 0;
  return ret;
};

//window EM: the block of site i, at random from the seed and i. The same site has the same i in
//all populations (only the sites in all of them are read), so it is in the same block in all
inline int site_block(unsigned long seed, size_t i, int nBlocks)
{
  //splitmix64
  unsigned long z = seed+i*0x9E3779B97F4A7C15UL;
  z = (z^(z>>30))*0xBF58476D1CE4E5B9UL;
  z = (z^(z>>27))*0x94D049BB133111EBUL;
  z = z^(z>>31);
  return ((z>>32)*nBlocks)>>32;//the high 32 bits times nBlocks (at most 65535), faster than z%nBlocks
}

//window EM: the sites are read into a Matrix for each block, with the rows of the block in its
//own chunks, so the sites of a block are next to each other in memory. nSites is the most sites
template <typename T>
void use_blocks(Matrix<T> *m, size_t nSites, int nBlocks, unsigned long seed)
{
  //the sites of a block are about binomial: room for the mean and 5 standard deviations, so mat
  //of a block hardly ever has to grow
  size_t mean = nSites/nBlocks;
  size_t per = mean+5*(size_t)sqrt((double)mean)+16;
  m->blocks = new Matrix<T>*[nBlocks];
  for(int b=0; b<nBlocks; b++){
    m->blocks[b] = alloc<T>(per, m->y);
    m->blocks[b]->chunks = new std::vector<T*>;
    //smaller chunks, every block has one that is partly filled. Not more than it needs with few sites
    m->blocks[b]->chunkLen = per*(m->y+2)<BLOCKCHUNKLEN ? per*(m->y+2) : BLOCKCHUNKLEN;
  }
  m->nBlocks = nBlocks;
  m->seed = seed;
  delete [] m->mat;
  m->mat = NULL;
  m->matLen = 0;
}

//room in mat for one more row
template <typename T>
void mat_grow(Matrix<T> *m)
{
  if(m->x<m->matLen)
    return;
  m->matLen = 2*m->matLen+1;
  T **mat = new T*[m->matLen];
  memcpy(mat, m->mat, sizeof(T*)*m->x);
  delete [] m->mat;
  m->mat = mat;
}

//room for the longest row (y+2 values) after the rows that are kept
template <typename T>
T *row_room(Matrix<T> *m)
{
  if(m->chunks->empty() || m->chunkUsed+m->y+2 > m->chunkLen){
    if(!m->chunks->empty())
      m->chunkAt++;
    m->chunkUsed = 0;
    if(m->chunkAt==m->chunks->size())
      m->chunks->push_back(new T[m->chunkLen]);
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
