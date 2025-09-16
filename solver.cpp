#include "solver.h"
#include "env_vars.h"
#include <complex>
#include <iostream>
#include <stdio.h>
#include <string>
#include "mkl.h"

void pardiso_error_msg(const int err)
{
  switch (err)
  {
    case -1:
      printf("pardiso: input inconsistent\n"); exit(1);
    case -2:
      printf("pardiso: not enough memory\n"); exit(1);
    case -3:
      printf("pardiso: reordering problem\n"); exit(1);
    case -4:
      printf("pardiso: zero pivot, numerical factorization or iterative refinement problem\n"); exit(1);
    case -5:
      printf("pardiso: unclassified (internal) error\n"); exit(1);
    case -6:
      printf("pardiso: reordering failed (matrix types 11 and 13 only)\n"); exit(1);
    case -7:
      printf("pardiso: diagonal matrix is singular\n"); exit(1);
    case -8:
      printf("pardiso: 32-bit integer overflow problem\n"); exit(1);
    case -9:
      printf("pardiso: not enough memory for OOC\n"); exit(1);
    case -10:
      printf("pardiso: error opening OOC files\n"); exit(1);
    case -11:
      printf("pardiso: read/write error with OOC files\n"); exit(1);
    case -12:
      printf("pardiso: (pardiso_64 only) pardiso_64 called from 32-bit library\n"); exit(1);
    default:
      break; // 0, no error
  }
}

// I mean, may be it is good for us to use void type.
// so that we can easily change between float, double, complex<float>, and complex<double>
void pardiso_solver::init(int mtype, int n, std::complex<double> *a, int *ia, int *ja, int prnt)
{
  // 1 real and structurally symmetric
  // 2 real and symmetric positive definite
  //-2 real and symmetric indefinite
  // 3 complex and structurally symmetric
  // 4 complex and Hermitian positive definite
  //-4 complex and Hermitian indefinite
  // 6 complex and symmetric
  //11 real and unsymmetric
  //13 complex and unsymmetric
  this->mtype = mtype;

  this->n = n;
#ifdef SINGLE_PRECISION
  int nnz = ia[n]; // c index
  printf("n = %d, nnz = %d\n",n,nnz);
  std::vector<std::complex<float> > af(nnz);
  for (int i=0; i<nnz; ++i) af[i] = a[i];
  this->a = af.data();
#else
  this->a = a;
#endif
  this->ia = ia;
  this->ja = ja;

  this->nrhs = 1;    // Number of right hand sides.
  for (int i = 0; i < 64; i++) iparm[i] = 0;

  iparm[0] = 1;         // No solver default
  iparm[1] = 2;         // the solver uses the nested dissection algorithm from the METIS package
  //iparm[1] = 3;       // parallel version
  iparm[7] = 2;      // iterative refinement step
#ifdef __SYMM_UP_TRI__
  iparm[9]  = 8;        // Perturb the pivot elements with 1E-8
  iparm[10] = 0;        // Use nonsymmetric permutation and scaling MPS
  iparm[12] = 0;        // improved accuracy using (non-)symmetric weighted matching
#else
  iparm[9]  = 13;       // Perturb the pivot elements with 1E-13
  iparm[10] = 1;        // Use nonsymmetric permutation and scaling MPS
  iparm[12] = 1;        // improved accuracy using (non-)symmetric weighted matching
#endif
  iparm[11] = 0;        // 0: Ax=b; 1: A^H x=b; 2: A^T x=b
  iparm[23] = 1;        // parallel fact
  iparm[24] = 0;        //Parallel forward/backward solve
  iparm[26] = 1;        // Input matrix checking
#ifdef SINGLE_PRECISION
  iparm[27] = 1;        // 0: double, 1: single
#else
  iparm[27] = 0;        // 0: double, 1: single
#endif
  iparm[34] = 1;        // 0: fortran-idx , 1: c-idx
  maxfct = 1;           // Maximum number of numerical factorizations.
  mnum   = 1;           // Which factorization to use.
  msglvl = prnt;        // Print statistical information
  error  = 0;           // Initialize error flag

  printf("start pardiso symbolic....\n");
  for (int i = 0; i < 64; i++) pt[i] = 0;
  phase = 11; // Reordering and Symbolic Factorization.
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,this->a,ia,ja,&idum, &nrhs, iparm, &msglvl, &ddum, &ddum, &error);
  printf("pardiso symbolic ends\n");
  pardiso_error_msg(error);

  printf("start pardiso numerical....\n");
  phase = 22; // Numerical factorization.
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,this->a,ia,ja, &idum, &nrhs, iparm, &msglvl, &ddum, &ddum, &error);
  pardiso_error_msg(error);
  printf("fact done\n");
  printf("num of refinements: %d\n",iparm[6]);
}

/*
void pardiso_solver::init(long long int mtype, long long int n, std::complex<double> *a, long long int *ia, long long int *ja, long long int prnt)
{
  // 1 real and structurally symmetric
  // 2 real and symmetric positive definite
  //-2 real and symmetric indefinite
  // 3 complex and structurally symmetric
  // 4 complex and Hermitian positive definite
  //-4 complex and Hermitian indefinite
  // 6 complex and symmetric
  //11 real and unsymmetric
  //13 complex and unsymmetric
  this->mtype = mtype;

  this->n = n;
#ifdef SINGLE_PRECISION
  int nnz = ia[n]; // c index
  printf("n = %d, nnz = %d\n",n,nnz);
  std::vector<std::complex<float> > af(nnz);
  for (int i=0; i<nnz; ++i) af[i] = a[i];
  this->a = af.data();
#else
  this->a = a;
#endif
  this->ia = ia;
  this->ja = ja;

  this->nrhs = 1;    // Number of right hand sides.
  for (int i = 0; i < 64; i++) iparm[i] = 0;

  iparm[0] = 1;         // No solver default
  iparm[1] = 2;         // the solver uses the nested dissection algorithm from the METIS package
  //iparm[1] = 3;       // parallel version
  //iparm[7] = 1000;    // iterative refinement step
  iparm[7] = -1000;     // iterative refinement step
#ifdef __SYMM_UP_TRI__
  iparm[9]  = 8;        // Perturb the pivot elements with 1E-8
  iparm[10] = 0;        // Use nonsymmetric permutation and scaling MPS
  iparm[12] = 0;        // improved accuracy using (non-)symmetric weighted matching
#else
  iparm[9]  = 13;       // Perturb the pivot elements with 1E-13
  iparm[10] = 1;        // Use nonsymmetric permutation and scaling MPS
  iparm[12] = 1;        // improved accuracy using (non-)symmetric weighted matching
#endif
  iparm[11] = 0;        // 0: Ax=b; 1: A^H x=b; 2: A^T x=b
  iparm[23] = 1;        // parallel fact
  iparm[26] = 1;        // Input matrix checking
#ifdef SINGLE_PRECISION
  iparm[27] = 1;        // 0: double, 1: single
#else
  iparm[27] = 0;        // 0: double, 1: single
#endif
  iparm[34] = 1;        // 0: fortran-idx , 1: c-idx
  maxfct = 1;           // Maximum number of numerical factorizations.
  mnum   = 1;           // Which factorization to use.
  msglvl = prnt;        // Print statistical information
  error  = 0;           // Initialize error flag

  printf("start pardiso symbolic....\n");
  for (int i = 0; i < 64; i++) pt[i] = 0;
  phase = 11; // Reordering and Symbolic Factorization.
  pardiso_64(pt,&maxfct,&mnum,&mtype,&phase,&n,this->a,ia,ja,&idum, &nrhs, iparm, &msglvl, &ddum, &ddum, &error);
  printf("pardiso symbolic ends\n");
  pardiso_error_msg(error);

  printf("start pardiso numerical....\n");
  phase = 22; // Numerical factorization.
  pardiso_64(pt,&maxfct,&mnum,&mtype,&phase,&n,this->a,ia,ja, &idum, &nrhs, iparm, &msglvl, &ddum, &ddum, &error);
  pardiso_error_msg(error);
  printf("fact done\n");
  printf("num of refinements: %d\n",iparm[6]);
}
*/

/*
void pardiso_solver::init(int mtype, int n, int nrhs, double *a, int *ia, int *ja)
{
  //1 real and structurally symmetric
  //2 real and symmetric positive definite
  //-2 real and symmetric indefinite
  //3 complex and structurally symmetric
  //4 complex and Hermitian positive definite
  //-4 complex and Hermitian indefinite
  //6 complex and symmetric
  //11 real and unsymmetric
  //13 complex and unsymmetric
  this->mtype = mtype;

  this->n = n;
#ifdef SINGLE_PRECISION
  int nnz = ia[n]; // c index
  printf("n = %d, nnz = %d\n",n,nnz);
  std::vector<float> af(nnz);
  for (int i=0; i<nnz; ++i) af[i] = a[i];
  this->a = af.data();
#else
  this->a = a;
#endif
  this->ia = ia;
  this->ja = ja;

  this->nrhs = nrhs;    // Number of right hand sides.
  for (int i = 0; i < 64; i++) iparm[i] = 0;

  iparm[0] = 1;         // No solver default
  //iparm[1] = 3;       // parallel version  //Fill-in reordering from METIS
  iparm[1] = 2;       // parallel version  // Fill-in reordering from METIS
  //iparm[7] = 1000;      // iterative refinement step
  iparm[7] = -1000;      // iterative refinement step
  iparm[9] = 8;        // Perturb the pivot elements with 1E-13
  iparm[10] = 0;        // Use nonsymmetric permutation and scaling MPS
  iparm[12] = 0;       // improved accuracy using (non-)symmetric weighted matching
  iparm[23] = 1;       // parallel fact
#ifdef SINGLE_PRECISION
  iparm[27] = 1;        // 0: double, 1: single
#else
  iparm[27] = 0;        // 0: double, 1: single
#endif
  iparm[30] = 3;        // partial solution for sparse right-hand sides and sparse solution.
  iparm[34] = 1;        // 0: fortran-idx , 1: c-idx
  maxfct = 1;           // Maximum number of numerical factorizations.
  mnum = 1;             // Which factorization to use.
  msglvl = 1;           // Print statistical information
  error = 0;            // Initialize error flag


  printf("start pardiso symbolic....\n");
  for (int i = 0; i < 64; i++) pt[i] = 0;
  phase = 11; // Reordering and Symbolic Factorization.
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,this->a,ia,ja,&idum, &nrhs, iparm, &msglvl, &ddum, &ddum, &error);
  printf("pardiso symbolic ends\n");
  pardiso_error_msg(error);

  printf("start pardiso numerical....\n");
  phase = 22; // Numerical factorization.
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,this->a,ia,ja, &idum, &nrhs, iparm, &msglvl, &ddum, &ddum, &error);
  pardiso_error_msg(error);
  printf("fact done\n");
  printf("num of refinements: %d\n",iparm[6]);
}
*/

void pardiso_solver::schur(int mtype, int n, std::complex<double> *a, int *ia, int *ja,std::complex<double> *x, int *perm)
{
  this->mtype = mtype;  // 13:Real complex unsymmetric matrix
  this->n = n;
#ifdef SINGLE_PRECISION
  int nnz = ia[n]; // c index
  printf("n = %d, nnz = %d\n",n,nnz);
  std::vector<std::complex<float> > af(nnz);
  for (int i=0; i<nnz; ++i) af[i] = a[i];
  this->a = af.data();
#else
  this->a = a;
#endif

  this->ia = ia;
  this->ja = ja;

  this->nrhs = 1;    // Number of right hand sides.
  for (int i = 0; i < 64; i++) iparm[i] = 0;

  iparm[0] = 1;         // No solver default
  iparm[1] = 2;         // Fill-in reordering from METIS
  //iparm[9] = 13;        // Perturb the pivot elements with 1E-13
  iparm[10] = 1;        // Use nonsymmetric permutation and scaling MPS
#ifdef SINGLE_PRECISION
  iparm[27] = 1;        // 0: double, 1: single
#else
  iparm[27] = 0;        // 0: double, 1: single
#endif
  iparm[34] = 1;        // 0: fortran-idx , 1: c-idx
  iparm[35] = 1;        // Schur matrix
  maxfct = 1;           // Maximum number of numerical factorizations.
  mnum = 1;             // Which factorization to use.
  msglvl = 0;           // Print statistical information
  error = 0;            // Initialize error flag

  for (int i = 0; i < 64; i++) pt[i] = 0;
  phase = 11; // Reordering and Symbolic Factorization.
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,this->a,ia,ja,perm, &nrhs, iparm, &msglvl, &ddum, x, &error);
  pardiso_error_msg(error);

  phase = 22; // Numerical factorization.
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,this->a,ia,ja,perm, &nrhs, iparm, &msglvl, &ddum,x,  &error);
  pardiso_error_msg(error);
  printf("fact done\n");
}

void schur(int mtype, int n, std::complex<double> *a, int *ia, int *ja,std::complex<double> *x, int *perm)
{
  void *pt[64];
  int iparm[64];
  int maxfct, mnum, phase, error, msglvl, idum;
  std::complex<double> ddum;

  //int nnz = ia[n]; // c index

  int nrhs = 1;    // Number of right hand sides.
  for (int i = 0; i < 64; i++) iparm[i] = 0;

  iparm[0] = 1;         // No solver default
  iparm[1] = 2;         // Fill-in reordering from METIS
  iparm[9] = 13;        // Perturb the pivot elements with 1E-13
  iparm[10] = 1;        // Use nonsymmetric permutation and scaling MPS
  iparm[27] = 0;        // 0: double, 1: single
  iparm[34] = 1;        // 0: fortran-idx , 1: c-idx
  iparm[35] = 1;        // Schur matrix
  maxfct = 1;           // Maximum number of numerical factorizations.
  mnum = 1;             // Which factorization to use.
  msglvl = 0;           // Print statistical information
  error = 0;            // Initialize error flag

  for (int i = 0; i < 64; i++) pt[i] = 0;
  phase = 11; // Reordering and Symbolic Factorization.
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,a,ia,ja,perm, &nrhs, iparm, &msglvl, &ddum, x, &error);
  pardiso_error_msg(error);

  phase = 22; // Numerical factorization.
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,a,ia,ja,perm, &nrhs, iparm, &msglvl, &ddum,x,  &error);
  pardiso_error_msg(error);
  printf("fact done\n");

  phase = -1; // Release internal memory.
  pardiso(pt, &maxfct, &mnum, &mtype, &phase,&n, &ddum, ia, ja, &idum, &nrhs, iparm, &msglvl, &ddum, &ddum, &error);
  pardiso_error_msg(error);
}

void schur(int mtype, int n, std::complex<double> *a, int *ia, int *ja,std::complex<float> *x, int *perm)
{
  void *pt[64];
  int iparm[64];
  int maxfct, mnum, phase, error, msglvl, idum;
  std::complex<float> ddum;

  int nnz = ia[n]; // c index
  std::vector<std::complex<float> > af(nnz);
  for (int i=0; i<nnz; ++i) af[i] = a[i];

  int nrhs = 1;    // Number of right hand sides.
  for (int i = 0; i < 64; i++) iparm[i] = 0;

  iparm[0] = 1;         // No solver default
  iparm[1] = 2;         // Fill-in reordering from METIS
  iparm[9] = 13;        // Perturb the pivot elements with 1E-13
  iparm[10] = 1;        // Use nonsymmetric permutation and scaling MPS
  iparm[27] = 1;        // 0: double, 1: single
  iparm[34] = 1;        // 0: fortran-idx , 1: c-idx
  iparm[35] = 1;        // Schur matrix
  maxfct = 1;           // Maximum number of numerical factorizations.
  mnum = 1;             // Which factorization to use.
  msglvl = 0;           // Print statistical information
  error = 0;            // Initialize error flag

  for (int i = 0; i < 64; i++) pt[i] = 0;
  phase = 11; // Reordering and Symbolic Factorization.
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,af.data(),ia,ja,perm, &nrhs, iparm, &msglvl, &ddum, x, &error);
  pardiso_error_msg(error);

  phase = 22; // Numerical factorization.
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,af.data(),ia,ja,perm, &nrhs, iparm, &msglvl, &ddum,x,  &error);
  pardiso_error_msg(error);
  printf("fact done\n");

  phase = -1; // Release internal memory.
  pardiso(pt, &maxfct, &mnum, &mtype, &phase,&n, &ddum, ia, ja, &idum, &nrhs, iparm, &msglvl, &ddum, &ddum, &error);
  pardiso_error_msg(error);
}


#if 0
void pardiso_solver::init(int mtype, int n, std::complex<float> *a, int *ia, int *ja)
{
  this->mtype = mtype;  // 13:Real complex unsymmetric matrix
  this->n = n;

#ifdef SINGLE_PRECISION
  this->a = a;
#endif
  this->ia = ia;
  this->ja = ja;

  this->nrhs = 1;    // Number of right hand sides.
  for (int i = 0; i < 64; i++) iparm[i] = 0;

  iparm[0] = 1;         /* No solver default */
  iparm[1] = 2;         /* Fill-in reordering from METIS */
  iparm[9] = 13;        /* Perturb the pivot elements with 1E-13 */
  iparm[10] = 1;        /* Use nonsymmetric permutation and scaling MPS */
  iparm[27] = 1;        // 0: double, 1: single
  iparm[34] = 1;        // 0: fortran-idx , 1: c-idx
  maxfct = 1;           /* Maximum number of numerical factorizations.  */
  mnum = 1;             /* Which factorization to use. */
  msglvl = 0;           /* Print statistical information  */
  error = 0;            /* Initialize error flag */

  for (int i = 0; i < 64; i++) pt[i] = 0;
  phase = 11; // Reordering and Symbolic Factorization.
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,this->a,ia,ja,&idum, &nrhs, iparm, &msglvl, &ddum, &ddum, &error);
  pardiso_error_msg(error);

  phase = 22; // Numerical factorization.
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,this->a,ia,ja, &idum, &nrhs, iparm, &msglvl, &ddum, &ddum, &error);
  pardiso_error_msg(error);
  //printf("fact done\n");
}
#endif

pardiso_solver::~pardiso_solver()
{
  phase = -1; // Release internal memory.
  pardiso(pt, &maxfct, &mnum, &mtype, &phase,&n, &ddum, ia, ja, &idum, &nrhs, iparm, &msglvl, &ddum, &ddum, &error);
  pardiso_error_msg(error);
}

void pardiso_solver::solve(std::complex<double> *b, std::complex<double> *x, int nh)
{
  printf("start pardiso solve....\n");
  phase = 33; // Back substitution and iterative refinement.
#ifdef SINGLE_PRECISION
  //int nnz = ia[n] - 1;
  std::vector<std::complex<float> > bf(n), xf(n);
  //bf.reserve(n);
  //xf.reserve(n);
  for (int i=0; i<n; ++i) {
    bf[i]= b[i];
    //xf.push_back(x[i]);
  }
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,a,ia,ja,&idum, &nh, iparm, &msglvl, bf.data(), xf.data(), &error);

  for (int i=0; i<n; ++i) x[i] = xf[i];
#else
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,a,ia,ja,&idum, &nh, iparm, &msglvl, b, x, &error);
#endif
  pardiso_error_msg(error);
  printf("num of refinements: %d\n",iparm[6]);
  //printf("solve done\n");
}
void pardiso_solver::solve(std::complex<double> *bx, int nh)
{
  printf("start pardiso solve....\n");
  iparm[5] = 1;
  std::complex<double> *sln;
  phase = 33; // Back substitution and iterative refinement.
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,a,ia,ja,&idum, &nh, iparm, &msglvl, bx, sln, &error);
  pardiso_error_msg(error);
  printf("num of refinements: %d\n",iparm[6]);
  //printf("solve done\n");
}

// c stype
// supports 0-based indexing
void spmv0(int *n, int mat_Type,int *ia, int *ja, std::complex<double> *a,std::complex<double> *in, std::complex<double> *out)
{
  if (mat_Type == 6) {
    char uplo = 'U'; // upper triangle matrix
    mkl_cspblas_zcsrsymv(&uplo,n,(MKL_Complex16*)a,ia,ja,(MKL_Complex16 *)in,(MKL_Complex16*)out);
  }
  else if (mat_Type == 13)
  {
    char tran = 'N';
    mkl_cspblas_zcsrgemv(&tran,n,(MKL_Complex16*)a,ia,ja,(MKL_Complex16 *)in,(MKL_Complex16 *)out);
  }
  else {
    printf("Unsupported mat_Type = %d\n",mat_Type);
    exit(1);
  }
}

void condest(std::vector<int> &ia, std::vector<int> &ja, std::vector<std::complex<double> > &a, pardiso_solver &ps)
{
  int n = ia.size()-1;
  int kase = 0;
  double ests[2] = {0,0};
  std::vector<std::complex<double> > v(n), x(n), xz(n);
  int isave[3];
  int cnt[2] = {0,0};
  int mat_Type = ps.get_mat_type();

  for (int iw = 0; iw<2; ++iw) {
    do {
      zlacn2(&n, (MKL_Complex16*)v.data(), (MKL_Complex16*)x.data(), &ests[iw], &kase, isave); // mkl
      // Op*x
      if (iw == 0) {
        if (kase == 1) {
          spmv0(&n,mat_Type,ia.data(),ja.data(),a.data(),x.data(),xz.data());
          for(int i=0; i<n; ++i) x[i] = xz[i];
        } else if (kase == 2) { // CT
          for(int i=0; i<n; ++i) x[i] = conj(x[i]);
          spmv0(&n,mat_Type,ia.data(),ja.data(),a.data(),x.data(),xz.data());
          for(int i=0; i<n; ++i) x[i] = conj(xz[i]);
        }
        ++cnt[0];
      }
      else {
        if (kase == 1) {
          ps.solve(x.data(),xz.data(),1);
          for(int i=0; i<n; ++i) x[i] = xz[i];
        } else if (kase == 2) { // CT
          for(int i=0; i<n; ++i) x[i] = conj(x[i]);
          ps.solve(x.data(),xz.data(),1);
          for(int i=0; i<n; ++i) x[i] = conj(xz[i]);
        }
        ++cnt[1];
      }
    } while( (kase == 1) || (kase == 2) );
  }
  std::cout << "Condition Num: " << ests[0]*ests[1] << std::endl;
  std::cout << "Op*x & OpCT*x: " << cnt[0] << ", " << cnt[1] << std::endl;
}




#if 0
void pardiso_solver::solve(std::complex<float> *b, std::complex<float> *x,int nh)
{
  phase = 33; // Back substitution and iterative refinement.
  pardiso(pt,&maxfct,&mnum,&mtype,&phase,&n,a,ia,ja,&idum, &nh, iparm, &msglvl, b, x, &error);
  pardiso_error_msg(error);
  //printf("solve done\n");
}
#endif

