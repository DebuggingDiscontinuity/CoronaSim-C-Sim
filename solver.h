#ifndef __SOLVER__
#define __SOLVER__
#include <vector>
#include <complex>
#include "env_vars.h"


class pardiso_solver
{
  void *pt[64];
  int iparm[64];
  int maxfct, mnum, phase, error, msglvl, mtype, nrhs, idum;
#ifdef SINGLE_PRECISION
  std::complex<float> ddum;
  std::complex<float> *a;
#else
  std::complex<double> ddum;
  std::complex<double> *a;
#endif
  int *ia;
  int *ja;
  int n;

public:

  pardiso_solver()
  {}

  void init(int mtype, int n, std::complex<double> *a, int *ia, int *ja, int prnt);
  //void init(long long int mtype, long long int n, std::complex<double> *a, long long int *ia, long long int *ja, long long int prnt);
  //void init(int mtype, int n, int nrhs, double *a, int *ia, int *ja);
  //void init(int mtype, int n, std::complex<float> *a, int *ia, int *ja);
  ~pardiso_solver();

  int get_mat_type () const {return mtype;}
  void schur(int mtype, int n, std::complex<double> *a, int *ia, int *ja,std::complex<double> *x, int *perm);
  void solve(std::complex<double> *b, std::complex<double> *x, int nh);
  void solve(std::complex<double> *bx, int nh);
  //void solve(std::complex<float> *b, std::complex<float> *x,int nh);
};

void schur(int mtype, int n, std::complex<double> *a, int *ia, int *ja,std::complex<float> *x, int *perm);
void schur(int mtype, int n, std::complex<double> *a, int *ia, int *ja,std::complex<double> *x, int *perm);

void condest(std::vector<int> &ia, std::vector<int> &ja, std::vector<std::complex<double> > &a, pardiso_solver &ps);

#endif
