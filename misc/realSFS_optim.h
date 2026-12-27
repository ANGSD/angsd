#include <vector>
#include "safreader.h"
#include "Matrix.hpp"
size_t calc_nsites(std::vector<persaf *> &pp,args *ar);
size_t parspace(std::vector<persaf *> &saf);
void setGloc(std::vector<persaf *> &saf,size_t nSites);
void delGloc(std::vector<persaf *> &saf,size_t nSites);
template <typename T>
int main_opt(args *arg);
//exp of the log likelihoods of the sites of gls (of each of its blocks for window EM)
template <typename T>
void exp_master(std::vector <Matrix<T> *> &gls,size_t nSites,int nThreads);
