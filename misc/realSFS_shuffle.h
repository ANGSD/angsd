#pragma once
#include <string>
#include <vector>
#include "Matrix.hpp"
#include "realSFS_args.h"

//realSFS shuffle: put the sites of saf files in -nblocks blocks at random, as window EM does
int main_shuffle(int argc,char **argv);

//a list of the blocks of a population that realSFS shuffle wrote, its first line says how
struct shuffle_list{
  int nBlocks;
  long seed;
  int pop;//population pop of nPop
  int nPop;
  std::vector<std::string> files;//the .saf.idx of the blocks
};
//returns 1 and fills l if fname is such a list, else 0
int shuffle_list_read(const char *fname,shuffle_list &l);

//window EM from the blocks of realSFS shuffle (the lists in arg->shuffled): the blocks are read
//one at a time, the next block is read by another thread during the em step of a block
struct shuffle_blocks;
shuffle_blocks *shuffle_blocks_open(args *arg);
int shuffle_blocks_n(shuffle_blocks *sb);
size_t shuffle_blocks_sites(shuffle_blocks *sb);
//the sites of block b of every population, valid until block b+2 is asked for
std::vector<Matrix<float> *> &shuffle_blocks_get(shuffle_blocks *sb,int b);
void shuffle_blocks_close(shuffle_blocks *sb);
