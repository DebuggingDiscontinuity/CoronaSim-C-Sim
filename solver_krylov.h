#ifndef __SOLVER_KRYLOV__
#define __SOLVER_KRYLOV__
#include <vector>
#include <complex>
#include "env_vars.h"
#include "solver.h"

class solver_krylov
{
private:
  int nv, nn;
  int L;
  pardiso_solver s;

  std::complex<double> *matA0, *matA1, *matA2, *matA3;
  int *iA0, *iA1, *iA2, *iA3;
  int *jA0, *jA1, *jA2, *jA3;

  std::vector<std::complex<double> > tempVec1, tempVec2, tempVec3;


public:
  void init(int lIpt, int nvIpt, int nnIpt,
            std::complex<double> *a,  int *ia,  int *ja,
            std::complex<double> *a1, int *ia1, int *ja1,
            std::complex<double> *a2, int *ia2, int *ja2,
            std::complex<double> *a3, int *ia3, int *ja3);
  void init(int lIpt, int nIpt, std::complex<double> *a,  int *ia,  int *ja);
  void BiCGstabL(std::vector<std::complex<double> > &rhs, std::vector<std::complex<double> > &sln);
  void MVP(std::complex<double> *vIpt, std::complex<double> *vOpt);
};

/*
{
private:
  std::vector<int> icntl, irc, info;
  std::vector<double> cntl, rinfo;

  nym::Array<std::complex<double>,1> aux;
  int iteg;
  char tran;
  std::complex<double> ZERO, ONE;
  int nmv;

  int LC_ON;

public:
  std::vector<MPI::Request> reqs;

  std::vector<int> d2p;

  std::vector<nym::Array<pd,2> > mcfs, mfcs;
  std::vector<std::vector<std::complex<double> > > sendbuf, recvbuf;
  int n_reduce;
  double corner_solution_time;
  int ierr, nloc, n, m, lwork;
  std::vector<std::complex<double> > work;
  std::pair<int,int> ds;
  std::vector<int> gflr;
  void init(const int n, const int m, const int LC_ON);

  ~solver_iter();
  void solve(std::complex<double> *x, std::complex<double> *b);
  void matvec(std::complex<double> *x, std::complex<double> *y);
  void lprevec();
  void rprevec();
  void recv_req();
  void send_req();
  void recv_step2(std::complex<double> *x);
};
*/

#endif


