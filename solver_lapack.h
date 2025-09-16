#ifndef __SOLVER_LAPACK__
#define __SOLVER_LAPACK__
#include <vector>
#include <complex>
#include "env_vars.h"

class lapack_solver
{
  lapack_int m, n, nrhs, lda, ldb, info;

public:

  lapack_solver(){}

  void dgeigen_symm(long dof, double *a, double *b, double *w, double *z, long num_eig);
  void deigen_symm(long dof, double *a, double *w, double *z, long num_eig);
  void zgeigen_symm(long dof, std::complex<double> *a, std::complex<double> *b, double *w, std::complex<double> *z, long num_eig);
  void zeigen_symm(long dof, std::complex<double> *a, double *w);
  void dgeigen_nonsymm(long dof, double *a, double *b, double *w, double *v);
  void zgeigen_nonsymm(long dof, std::complex<double> *a, std::complex<double> *b, std::complex<double> *w, std::complex<double> *v);
  long z_least_square(long ls_method, double ls_rcond, long row, long col, std::complex<double> *a, std::complex<double> *b);
  long d_least_square(long ls_method, double ls_rcond, long row, long col, double *a, double *b);

  double d_residual(long row, long col, double *a, double *b, double *x);
  double d_residual2(long row, long col, double *a, double *b, double *x);
  double z_residual(long row, long col, std::complex<double> *a, std::complex<double> *b, std::complex<double> *x);

  void norm_solve(long row, long col, std::complex<double> *a, std::complex<double> *b);
  void solve(lapack_int dof, std::complex<double> *a, std::complex<double> *b);
  void singularValue(long row, long col, long sml, std::complex<double> *a, double *s);
  void conditionNumber(long dof, std::complex<double> *a, double freq);
  void writeMfile(lapack_int dof, std::complex<double> *a, double freq, std::string fileName);

};

#endif
