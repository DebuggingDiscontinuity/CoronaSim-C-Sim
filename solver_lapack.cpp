#include <iostream>
#include <complex>
#include <vector>
#include <cmath>
#include <string>
#include <cstdlib>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <set>
#include <limits>
#include "env_vars.h"
#include "array.h"
//#include "numeric.h"
#include "solver_lapack.h"

/* ZSYSV prototype */
//extern void zsysv( char* uplo, long* n, long* nrhs, std::complex<double>* a, long* lda,
//                   long* ipiv, std::complex<double>* b, long* ldb, std::complex<double>* work,
//                   long* lwork, long* info );


void lapack_solver::dgeigen_symm(long dof, double *a, double *b, double *w, double *z, long num_eig) {

  n   = dof;
  lda = dof;
  ldb = dof;

  /* Solve the generalized eigen-value problem A*X = lambda*B*X */

  // Computes all eigenvalues and, optionally, eigenvectors of
  // a real generalized symmetric definite eigenproblem using a divide and conquer method.

  // lapack_int itype
  // if itype = 1, the problem type is A*x = lambda*B*x;
  // if itype = 2, the problem type is A*B*x = lambda*x;
  // if itype = 3, the problem type is B*A*x = lambda*x.
  lapack_int itype = 1;

  // char jobz
  // if jobz = 'N', then compute eigenvalues only.
  // if jobz = 'V', then compute eigenvalues and eigenvectors.
  char jobz = 'V';

  // char uplo
  // if uplo = 'U', arrays a and b store the upper triangles of A and B;
  // if uplo = 'L', arrays a and b store the lower triangles of A and B.
  char uplo = 'U';

  // char range
  // if range = 'A', the routine computes all eigenvalues.
  // if range = 'V', the routine computes eigenvalues w[i] in the half-open interval: vl<w[i]¡Üvu.
  // if range = 'I', the routine computes eigenvalues with indices il to iu.
  char range = 'I';

  // double vl, vu
  // if range = 'V', the lower and upper bounds of the interval to be searched for eigenvalues. Constraint: vl < vu.
  // if range = 'A' or 'I', vl and vu are not referenced.
  double vl = 0.0, vu = 0.0;

  // lapack_int il, iu
  // if range = 'I', the indices in ascending order of the smallest and largest eigenvalues to be returned.
  // Constraint: 1 ¡Ü il ¡Ü iu ¡Ü n, if n > 0; il=1 and iu=0, if n = 0.
  // if range = 'A' or 'V', il and iu are not referenced.
  lapack_int il = n - num_eig + 1, iu = n;

  // lapack_int ldz
  // the leading dimension of the output array z. Constraints: ldz ¡Ý 1;
  // if jobz = 'V', ldz ¡Ý max(1, n) for column major layout and ldz ¡Ý max(1, m) for row major layout.
  lapack_int ldz = num_eig; // = iu - il + 1;

  // double abstol
  double abstol = 2*LAPACKE_dlamch('S');

  // lapack_int* m
  // the total number of eigenvalues found, 0 ¡Ü m ¡Ü n.
  // if range = 'A', m = n, and if range = 'I', m = iu-il+1.
  std::vector<lapack_int> m(1);

  // double* w
  // size at least max(1, n).
  // the first m elements of w contain the selected eigenvalues in ascending order.

  // double* z
  // size at least max(1, ldz*m) for column major layout and max(1, ldz*n) for row major layout.
  // If jobz = 'V', then if info = 0, the first m columns of z contain the orthonormal eigenvectors of the matrix A corresponding
  //   to the selected eigenvalues, with the i-th column of z holding the eigenvector associated with w[i - 1].
  // The eigenvectors are normalized as follows:
  //   if itype = 1 or 2, ZT*B*Z = I;
  //   if itype = 3, ZT*inv(B)*Z = I;
  // If jobz = 'N', then z is not referenced.
  // If an eigenvector fails to converge, then that column of z contains the latest approximation to the eigenvector,
  //   and the index of the eigenvector is returned in ifail.
  // Note: you must ensure that at least max(1,m) columns are supplied in the array z;
  //   if range = 'V', the exact value of m is not known in advance and an upper bound must be used.

  // lapack_int* ifail
  // Array, size at least max(1, n).
  // if jobz = 'V', then if info = 0, the first m elements of ifail are zero;
  //   if info > 0, the ifail contains the indices of the eigenvectors that failed to converge.
  // if jobz = 'N', then ifail is not referenced.
  std::vector<lapack_int> ifail(n);

  // Computes all eigenvalues and, optionally, eigenvectors
  // info = LAPACKE_dsygv ( LAPACK_ROW_MAJOR, itype, jobz, uplo, n, (double*) a, lda, (double*) b, ldb, (double*) w);

  // divide and conquer
  // info = LAPACKE_dsygvd( LAPACK_ROW_MAJOR, itype, jobz, uplo, n, (double*) a, lda, (double*) b, ldb, (double*) w);

  // Computes selected eigenvalues and, optionally,
  // eigenvectors of a real generalized symmetric definite eigenproblem.
  info = LAPACKE_dsygvx ( LAPACK_ROW_MAJOR, itype, jobz, range, uplo, n, (double*) a, lda, (double*) b, ldb,
                          vl, vu, il, iu, abstol, m.data(), (double*) w, (double*) z, ldz, ifail.data());


  /* Check for the exact singularity */
  if( info != 0 ) {
    printf( "The eigen solution failed. info = %d\n", info );fflush(stdout);
    exit( 1 );
  }
  else {

    //for (long ii = 0; ii < num_eig; ++ ii) {
    //  printf("\nlambda[%d] = %e", ii,w[ii]);
    //}

    printf( "\nGeneralized eigen-value problem solved.\n" );fflush(stdout);
  }
}


void lapack_solver::deigen_symm(long dof, double *a, double *w, double *z, long num_eig) {

  n   = dof;
  lda = dof;

  //-* Solve the standard eigen-value problem A*X = lambda*X *-/

  // Computes selected eigenvalues and, optionally,
  // eigenvectors of a symmetric matrix.

  // char jobz
  // if jobz = 'N', then compute eigenvalues only.
  // if jobz = 'V', then compute eigenvalues and eigenvectors.
  char jobz = 'V';

  // char uplo
  // if uplo = 'U', arrays a and b store the upper triangles of A and B;
  // if uplo = 'L', arrays a and b store the lower triangles of A and B.
  char uplo = 'U';

  // char range
  // If range = 'A' , all eigenvalues will be found.
  // If range = 'V' , all eigenvalues in the half-open interval ( vl , vu ] will be found.
  // If range = 'I' , the eigenvalues with indices il through iu will be found.
  char range = 'I';

  // double vl, vu
  // if range = 'V', the lower and upper bounds of the interval to be searched for eigenvalues. Constraint: vl < vu.
  // if range = 'A' or 'I', vl and vu are not referenced.
  double vl = 0.0, vu = 0.0;

  // lapack_int il, iu
  // if range = 'I', the indices in ascending order of the smallest and largest eigenvalues to be returned.
  // Constraint: 1 ¡Ü il ¡Ü iu ¡Ü n, if n > 0; il=1 and iu=0, if n = 0.
  // if range = 'A' or 'V', il and iu are not referenced.
  lapack_int il = n - num_eig + 1, iu = n;

  // lapack_int ldz
  // the leading dimension of the output array z. Constraints: ldz ¡Ý 1;
  // if jobz = 'V', ldz ¡Ý max(1, n) for column major layout and ldz ¡Ý max(1, m) for row major layout.
  lapack_int ldz = num_eig; // = iu - il + 1;

  // double abstol
  double abstol = 2*LAPACKE_dlamch('S');

  // lapack_int* m
  // the total number of eigenvalues found, 0 ¡Ü m ¡Ü n.
  // if range = 'A', m = n, and if range = 'I', m = iu-il+1.
  std::vector<lapack_int> m(1);

  // double* w
  // size at least max(1, n).
  // the first m elements of w contain the selected eigenvalues in ascending order.

  // double* z
  // size at least max(1, ldz*m) for column major layout and max(1, ldz*n) for row major layout.
  // If jobz = 'V', then if info = 0, the first m columns of z contain the orthonormal eigenvectors of the matrix A corresponding
  //   to the selected eigenvalues, with the i-th column of z holding the eigenvector associated with w[i - 1].
  // The eigenvectors are normalized as follows:
  //   if itype = 1 or 2, ZT*B*Z = I;
  //   if itype = 3, ZT*inv(B)*Z = I;
  // If jobz = 'N', then z is not referenced.
  // If an eigenvector fails to converge, then that column of z contains the latest approximation to the eigenvector,
  //   and the index of the eigenvector is returned in ifail.
  // Note: you must ensure that at least max(1,m) columns are supplied in the array z;
  //   if range = 'V', the exact value of m is not known in advance and an upper bound must be used.

  // lapack_int* ifail
  // Array, size at least max(1, n).
  // if jobz = 'V', then if info = 0, the first m elements of ifail are zero;
  //   if info > 0, the ifail contains the indices of the eigenvectors that failed to converge.
  // if jobz = 'N', then ifail is not referenced.
  std::vector<lapack_int> ifail(n);

  // Computes selected eigenvalues and, optionally,
  // eigenvectors of a symmetric matrix.
  info = LAPACKE_dsyevx ( LAPACK_ROW_MAJOR, jobz, range, uplo, n, (double*) a, lda,
                          vl, vu, il, iu, abstol, m.data(), (double*) w, (double*) z, ldz, ifail.data());


  //-* Check for the exact singularity *-/
  if( info != 0 ) {
    printf( "The eigen solution failed. info = %d\n", info );fflush(stdout);
    exit( 1 );
  }
  else {

    //for (long ii = 0; ii < num_eig; ++ ii) {
    //  printf("\nlambda[%d] = %e", ii,w[ii]);
    //}

    printf( "\nGeneralized eigen-value problem solved.\n" );fflush(stdout);
  }
}


void lapack_solver::zgeigen_symm(long dof, std::complex<double> *a, std::complex<double> *b, double *w, std::complex<double> *z, long num_eig) {

  n   = dof;
  lda = dof;
  ldb = dof;

  /* Solve the generalized eigen-value problem A*X = lambda*B*X */

  // Computes all eigenvalues and, optionally, eigenvectors of
  // a real generalized symmetric definite eigenproblem using a divide and conquer method.

  // lapack_int itype
  // if itype = 1, the problem type is A*x = lambda*B*x;
  // if itype = 2, the problem type is A*B*x = lambda*x;
  // if itype = 3, the problem type is B*A*x = lambda*x.
  lapack_int itype = 1;

  // char jobz
  // if jobz = 'N', then compute eigenvalues only.
  // if jobz = 'V', then compute eigenvalues and eigenvectors.
  char jobz = 'V';

  // char uplo
  // if uplo = 'U', arrays a and b store the upper triangles of A and B;
  // if uplo = 'L', arrays a and b store the lower triangles of A and B.
  char uplo = 'U';

  // char range
  // if range = 'A', the routine computes all eigenvalues.
  // if range = 'V', the routine computes eigenvalues w[i] in the half-open interval: vl<w[i]¡Üvu.
  // if range = 'I', the routine computes eigenvalues with indices il to iu.
  char range = 'I';

  // double vl, vu
  // if range = 'V', the lower and upper bounds of the interval to be searched for eigenvalues. Constraint: vl < vu.
  // if range = 'A' or 'I', vl and vu are not referenced.
  double vl = 0.0, vu = 0.0;

  // lapack_int il, iu
  // if range = 'I', the indices in ascending order of the smallest and largest eigenvalues to be returned.
  // Constraint: 1 ¡Ü il ¡Ü iu ¡Ü n, if n > 0; il=1 and iu=0, if n = 0.
  // if range = 'A' or 'V', il and iu are not referenced.
  lapack_int il = n - num_eig + 1, iu = n;

  // lapack_int ldz
  // the leading dimension of the output array z. Constraints: ldz ¡Ý 1;
  // if jobz = 'V', ldz ¡Ý max(1, n) for column major layout and ldz ¡Ý max(1, m) for row major layout.
  lapack_int ldz = num_eig; // = iu - il + 1;

  // double abstol
  double abstol = 2*LAPACKE_dlamch('S');

  // lapack_int* m
  // the total number of eigenvalues found, 0 ¡Ü m ¡Ü n.
  // if range = 'A', m = n, and if range = 'I', m = iu-il+1.
  std::vector<lapack_int> m(1);

  // double* w
  // size at least max(1, n).
  // the first m elements of w contain the selected eigenvalues in ascending order.

  // double* z
  // size at least max(1, ldz*m) for column major layout and max(1, ldz*n) for row major layout.
  // If jobz = 'V', then if info = 0, the first m columns of z contain the orthonormal eigenvectors of the matrix A corresponding
  //   to the selected eigenvalues, with the i-th column of z holding the eigenvector associated with w[i - 1].
  // The eigenvectors are normalized as follows:
  //   if itype = 1 or 2, ZT*B*Z = I;
  //   if itype = 3, ZT*inv(B)*Z = I;
  // If jobz = 'N', then z is not referenced.
  // If an eigenvector fails to converge, then that column of z contains the latest approximation to the eigenvector,
  //   and the index of the eigenvector is returned in ifail.
  // Note: you must ensure that at least max(1,m) columns are supplied in the array z;
  //   if range = 'V', the exact value of m is not known in advance and an upper bound must be used.

  // lapack_int* ifail
  // Array, size at least max(1, n).
  // if jobz = 'V', then if info = 0, the first m elements of ifail are zero;
  //   if info > 0, the ifail contains the indices of the eigenvectors that failed to converge.
  // if jobz = 'N', then ifail is not referenced.
  std::vector<lapack_int> ifail(n);

  // Computes all eigenvalues and, optionally, eigenvectors
  // info = LAPACKE_dsygv ( LAPACK_ROW_MAJOR, itype, jobz, uplo, n, (double*) a, lda, (double*) b, ldb, (double*) w);

  // divide and conquer
  // info = LAPACKE_dsygvd( LAPACK_ROW_MAJOR, itype, jobz, uplo, n, (double*) a, lda, (double*) b, ldb, (double*) w);

  // Computes selected eigenvalues and, optionally,
  // eigenvectors of a real generalized symmetric definite eigenproblem.
  info = LAPACKE_zhegvx ( LAPACK_ROW_MAJOR, itype, jobz, range, uplo, n, (MKL_Complex16*) a, lda, (MKL_Complex16*) b, ldb,
                          vl, vu, il, iu, abstol, m.data(), (double*) w, (MKL_Complex16*) z, ldz, ifail.data());


  /* Check for the exact singularity */
  if( info != 0 ) {
    printf( "The eigen solution failed. info = %d\n", info );fflush(stdout);
    exit( 1 );
  }
  else {

    //for (long ii = 0; ii < num_eig; ++ ii) {
    //  printf("\nlambda[%d] = %e", ii,w[ii]);
    //}

    printf( "\nGeneralized eigen-value problem solved.\n" );fflush(stdout);
  }
}


void lapack_solver::zeigen_symm(long dof, std::complex<double> *a, double *w) {

  n   = dof;
  lda = dof;

  /* Computes all eigenvalues and, optionally, eigenvectors of a Hermitian matrix. */

  // char jobz
  // if jobz = 'N', then compute eigenvalues only.
  // if jobz = 'V', then compute eigenvalues and eigenvectors.
  char jobz = 'N';

  // char uplo
  // if uplo = 'U', arrays a and b store the upper triangles of A and B;
  // if uplo = 'L', arrays a and b store the lower triangles of A and B.
  char uplo = 'U';

  info = LAPACKE_zheev( LAPACK_ROW_MAJOR, jobz, uplo, n, (MKL_Complex16*) a, lda, (double*) w );

  /* Check for the exact singularity */
  if( info != 0 ) {
    printf( "The eigen solution failed. info = %d\n", info );fflush(stdout);
    exit( 1 );
  }
  else {

    //for (long ii = 0; ii < num_eig; ++ ii) {
    //  printf("\nlambda[%d] = %e", ii,w[ii]);
    //}

    printf( "\nEigen-value problem solved.\n" );fflush(stdout);
  }
}


void lapack_solver::dgeigen_nonsymm(long dof, double *a, double *b, double *w, double *v) {

  n   = dof;
  lda = dof;
  ldb = dof;

  /* Computes the generalized eigenvalues, */
  /* and the left and/or right generalized eigenvectors for a pair of nonsymmetric matrices.*/

  // char jobvl
  // if jobvl = 'N', the left generalized eigenvectors are not computed;
  // if jobvl = 'V', the left generalized eigenvectors are computed.
  char jobvl = 'N';
  double* vl = NULL; // Not referenced

  // char jobvr
  // if jobvr = 'N', the right generalized eigenvectors are not computed;
  // if jobvr = 'V', the right generalized eigenvectors are computed.
  char jobvr = 'V';

  // lapack_int ldvl, ldvr
  // The leading dimensions of the output matrices vl and vr, respectively.
  // Constraints:
  // ldvl¡Ý 1. If jobvl = 'V', ldvl¡Ý max(1, n).
  // ldvr¡Ý 1. If jobvr = 'V', ldvr¡Ý max(1, n).
  lapack_int ldvl = 1, ldvr = n;

  // double* alphar, double* alphai
  // Arrays, size at least max(1, n) each.
  // Contain values that form generalized eigenvalues in real flavors.
  double * alphar = new double[n];
  double * alphai = new double[n];

  // double* beta
  // Array, size at least max(1, n).
  double * beta = new double[n];

  // On exit, (alphar[j] + alphai[j]*i)/beta[j], j=0,..., n - 1, are the generalized eigenvalues.
  // if alphai[j] is zero, then the j-th eigenvalue is real;
  // if positive, then the j-th and (j+1)-st eigenvalues are a complex conjugate pair, with alphai[j+1] negative.

  // (double*) vr = v
  // vr (size at least max(1, ldvr*n)). Contains the matrix of right generalized eigenvectors VR.
  // if jobvr = 'V', the right generalized eigenvectors vj are stored one after another in the columns of VR,
  // in the same order as their eigenvalues. Each eigenvector is scaled so the largest component has abs(Re) + abs(Im) = 1.

  // if jobvr = 'N', vr is not referenced.

  // if the j-th eigenvalue is real, then The k-th component of the j-th right eigenvector vj is stored in
  // vr[(k - 1) + (j - 1)*ldvr] for column major layout and in
  // vr[(k - 1)*ldvr + (j - 1)] for row major layout.

  // if the j-th and (j+1)-st eigenvalues form a complex conjugate pair,
  // then the k-th components of thej-th right eigenvector vj can be computed as
  // vr[(k - 1) + (j - 1)*ldvr] + i*vr[(k - 1) + j*ldvr] for column major layout and
  // vr[(k - 1)*ldvr + (j - 1)] + i*vr[(k - 1)*ldvr + j] for row major layout.
  // Similarly, the k-th components of the right eigenvector j+1 v{j+1} can be computed as
  // vr[(k - 1) + (j - 1)*ldvr] - i*vr[(k - 1) + j*ldvr] for column major layout and
  // vr[(k - 1)*ldvr + (j - 1)] - i*vr[(k - 1)*ldvr + j] for row major layout..

  // Application Notes
  // The quotients alphar[j]/beta[j] and alphai[j]/beta[j] may easily over- or underflow,
  // and beta[j] may even be zero. Thus, you should avoid simply computing the ratio.
  // However, alphar and alphai (for real flavors) or alpha (for complex flavors) will be
  // always less than and usually comparable with norm(A) in magnitude,
  // and beta always less than and usually comparable with norm(B).

  info = LAPACKE_dggev( LAPACK_ROW_MAJOR, jobvl, jobvr, n, (double*) a, lda, (double*) b, ldb,
                        (double*) alphar, (double*) alphai, (double*) beta, (double*) vl, ldvl, (double*) v, ldvr );

  /* Check for the exact singularity */
  if( info != 0 ) {
    printf( "The eigen solution failed. info = %d\n", info );fflush(stdout);
    delete [] alphar;
    delete [] alphai;
    delete [] beta;
    exit( 1 );
  }
  else {

    for (long ii = 0; ii < n; ++ ii) {
      if (fabs(alphai[ii])>1e-8) {printf("\n alphai[%d] = %e", ii,alphai[ii]);fflush(stdout);}
      if (fabs(beta[ii])  <1e-8) {printf("\n   beta[%d] = %e", ii,beta[ii]);  fflush(stdout);}
      w[ii] = alphar[ii] / beta[ii];
      //printf("\nlambda[%d] = %e", ii,w[ii]);
    }

    delete [] alphar;
    delete [] alphai;
    delete [] beta;

    printf( "\nGeneralized eigen-value problem solved.\n" );fflush(stdout);
  }
}

void lapack_solver::zgeigen_nonsymm(long dof, std::complex<double> *a, std::complex<double> *b, std::complex<double> *w, std::complex<double> *v) {

  n   = dof;
  lda = dof;
  ldb = dof;

  /* Computes the generalized eigenvalues, */
  /* and the left and/or right generalized eigenvectors for a pair of nonsymmetric matrices.*/

  // char jobvl
  // if jobvl = 'N', the left generalized eigenvectors are not computed;
  // if jobvl = 'V', the left generalized eigenvectors are computed.
  char jobvl = 'N';
  MKL_Complex16 * vl = NULL; // Not referenced

  // char jobvr
  // if jobvr = 'N', the right generalized eigenvectors are not computed;
  // if jobvr = 'V', the right generalized eigenvectors are computed.
  char jobvr = 'V';

  // lapack_int ldvl, ldvr
  // The leading dimensions of the output matrices vl and vr, respectively.
  // Constraints:
  // ldvl¡Ý 1. If jobvl = 'V', ldvl¡Ý max(1, n).
  // ldvr¡Ý 1. If jobvr = 'V', ldvr¡Ý max(1, n).
  lapack_int ldvl = 1, ldvr = n;

  // double* alphar, double* alphai
  // Arrays, size at least max(1, n) each.
  // Contain values that form generalized eigenvalues in real flavors.
  MKL_Complex16 * alpha = new MKL_Complex16[n];

  // double* beta
  // Array, size at least max(1, n).
  MKL_Complex16 * beta = new MKL_Complex16[n];

  // On exit, (alphar[j] + alphai[j]*i)/beta[j], j=0,..., n - 1, are the generalized eigenvalues.
  // if alphai[j] is zero, then the j-th eigenvalue is real;
  // if positive, then the j-th and (j+1)-st eigenvalues are a complex conjugate pair, with alphai[j+1] negative.

  // (double*) vr = v
  // vr (size at least max(1, ldvr*n)). Contains the matrix of right generalized eigenvectors VR.
  // if jobvr = 'V', the right generalized eigenvectors vj are stored one after another in the columns of VR,
  // in the same order as their eigenvalues. Each eigenvector is scaled so the largest component has abs(Re) + abs(Im) = 1.

  // if jobvr = 'N', vr is not referenced.

  // if the j-th eigenvalue is real, then The k-th component of the j-th right eigenvector vj is stored in
  // vr[(k - 1) + (j - 1)*ldvr] for column major layout and in
  // vr[(k - 1)*ldvr + (j - 1)] for row major layout.

  // if the j-th and (j+1)-st eigenvalues form a complex conjugate pair,
  // then the k-th components of thej-th right eigenvector vj can be computed as
  // vr[(k - 1) + (j - 1)*ldvr] + i*vr[(k - 1) + j*ldvr] for column major layout and
  // vr[(k - 1)*ldvr + (j - 1)] + i*vr[(k - 1)*ldvr + j] for row major layout.
  // Similarly, the k-th components of the right eigenvector j+1 v{j+1} can be computed as
  // vr[(k - 1) + (j - 1)*ldvr] - i*vr[(k - 1) + j*ldvr] for column major layout and
  // vr[(k - 1)*ldvr + (j - 1)] - i*vr[(k - 1)*ldvr + j] for row major layout..

  // Application Notes
  // The quotients alphar[j]/beta[j] and alphai[j]/beta[j] may easily over- or underflow,
  // and beta[j] may even be zero. Thus, you should avoid simply computing the ratio.
  // However, alphar and alphai (for real flavors) or alpha (for complex flavors) will be
  // always less than and usually comparable with norm(A) in magnitude,
  // and beta always less than and usually comparable with norm(B).

  //lapack_int LAPACKE_zggev( int matrix_layout, char jobvl, char jobvr, lapack_int n, lapack_complex_double* a, lapack_int lda,
  //                          lapack_complex_double* b, lapack_int ldb, lapack_complex_double* alpha, lapack_complex_double* beta,
  //                          lapack_complex_double* vl, lapack_int ldvl, lapack_complex_double* vr, lapack_int ldvr );

  info = LAPACKE_zggev( LAPACK_ROW_MAJOR, jobvl, jobvr, n, (MKL_Complex16*) a, lda, (MKL_Complex16*) b, ldb,
                        (MKL_Complex16*) alpha, (MKL_Complex16*) beta,
                        (MKL_Complex16*) vl, ldvl, (MKL_Complex16*) v, ldvr );

  /* Check for the exact singularity */
  if( info != 0 ) {
    printf( "The eigen solution failed. info = %d\n", info );fflush(stdout);
    delete [] alpha;
    delete [] beta;
    exit( 1 );
  }
  else {

    double ar, ai, br, bi;
    for (long ii = 0; ii < n; ++ ii) {
      //if (std::abs(alphai[ii])>1e-8) {printf("\n alphai[%d] = %e", ii,alphai[ii]);fflush(stdout);}
      //if (std::abs(beta[ii])  <1e-8) {printf("\n   beta[%d] = %e", ii,beta[ii]);  fflush(stdout);}
      ar = alpha[ii].real; ai = alpha[ii].imag;
      br = beta[ii].real;  bi = beta[ii].imag;
      w[ii] = std::complex<double>(ar,ai) / std::complex<double>(br,bi);
      //printf("\nlambda[%d] = %e", ii,w[ii]);
    }

    delete [] alpha;
    delete [] beta;

    printf( "\nGeneralized eigen-value problem solved.\n" );fflush(stdout);
  }
}


long lapack_solver::z_least_square(long ls_method, double ls_rcond, long row, long col, std::complex<double> *a, std::complex<double> *b) {

  m    = row;
  n    = col;
  nrhs = 1;
  lda  = n;
  ldb  = nrhs;

  //condition ? value_if_true : value_if_false
  int min_order = m<n ? m : n;

  double* s;
  lapack_int rank;

  // =================================================================================================

  /* This only works for full-rank matrices. */

  /* Uses QR or LQ factorization to solve a overdetermined or underdetermined linear system with full rank matrix. */

  // char trans
  // Must be 'N', 'T', or 'C'.
  // If trans = 'N', the linear system involves matrix A;
  // If trans = 'T', the linear system involves the transposed matrix AT (for real flavors only);
  // If trans = 'C', the linear system involves the conjugate-transposed matrix AH (for complex flavors only).

  //char trans = 'N';

  //info = LAPACKE_zgels( LAPACK_ROW_MAJOR, trans, m, n, nrhs, (lapack_complex_double*) a, lda, (lapack_complex_double*) b, ldb);

  // a
  // On exit, overwritten by the factorization data as follows:
  // if m¡Ýn, array a contains the details of the QR factorization of the matrix A as returned by ?geqrf;
  // if m<n, array a contains the details of the LQ factorization of the matrix A as returned by ?gelqf.

  // b
  // If info = 0, b overwritten by the solution vectors, stored columnwise:
  //   if trans = 'N' and m¡Ýn, rows 1 to n of b contain the least squares solution vectors; the residual sum of squares for the solution in each column is given by the sum of squares of modulus of elements n+1 to m in that column;
  //   if trans = 'N' and m<n, rows 1 to n of b contain the minimum norm solution vectors;
  //   if trans = 'T' or 'C' and m¡Ýn, rows 1 to m of b contain the minimum norm solution vectors;
  //   if trans = 'T' or 'C' and m<n, rows 1 to m of b contain the least squares solution vectors; the residual sum of squares for the solution in each column is given by the sum of squares of modulus of elements m+1 to n in that column.

  // =================================================================================================

  /* Computes the minimum-norm solution to a linear least squares problem using the singular value decomposition of A. */

  if (ls_method == 1) {

    // double* s
    // Array, size at least max(1, min(m, n)). The singular values of A in decreasing order. The condition number of A in the 2-norm is
    // k2(A) = s(1)/ s(min(m, n)).
    s = new double[min_order];

    // double rcond
    // rcond is used to determine the effective rank of A. Singular values s(i) ¡Ü rcond *s(1) are treated as zero.
    // If rcond < 0, machine precision is used instead.
    // double rcond = - 1E-16;

    // lapack_int* rank
    // The effective rank of A, that is, the number of singular values which are greater than rcond *s(1).
    // lapack_int rank;

    info = LAPACKE_zgelss( LAPACK_ROW_MAJOR, m, n, nrhs, (lapack_complex_double*) a, lda, (lapack_complex_double*) b, ldb,
                           s, ls_rcond, &rank );

    if( info != 0 ) {
      printf( "The least square solution failed. info = %d\n", info );fflush(stdout);
      delete [] s;
      exit( 1 );
    }
    else {
      printf( "\n\tThe       rank       of matrix A is %d.", rank);fflush(stdout);
      printf( "\n\tThe condition number of matrix A is %g.", s[0]/s[min_order-1]);fflush(stdout);
      delete [] s;
    }

  }

  // =================================================================================================

  /* Computes the minimum-norm solution to a linear least squares problem using a complete orthogonal factorization of A. */

  else if (ls_method == 2) {

    // lapack_int* jpvt
    // Array, size at least max(1, n).
    // On entry, if jpvt[i - 1]¡Ù 0, the i-th column of A is permuted to the front of AP, otherwise the i-th column of A is a free column.
    // On exit, if jpvt[i - 1]= k, then the i-th column of AP was the k-th column of A.
    lapack_int* jpvt; jpvt = new lapack_int[n]; for (int ii = 0; ii < n; ++ ii) jpvt[ii] = 0;

    // double rcond
    // rcond is used to determine the effective rank of A, which is defined as the order of the largest leading triangular submatrix R11 in the QR factorization with pivoting of A, whose estimated condition number < 1/rcond.
    // double rcond = 1E-4; //std::numeric_limits<double>::denorm_min();

    // lapack_int* rank
    // The effective rank of A, that is, the order of the submatrix R11.
    // This is the same as the order of the submatrix T11 in the complete orthogonal factorization of A.
    // lapack_int rank;

    info = LAPACKE_zgelsy( LAPACK_ROW_MAJOR, m, n, nrhs, (lapack_complex_double*) a, lda, (lapack_complex_double*) b, ldb,
                           jpvt, ls_rcond, &rank );

    delete []jpvt;

    if( info != 0 ) {
      printf( "The least square solution failed. info = %d\n", info );fflush(stdout);
      exit( 1 );
    }
    else {
      printf( "\n\tThe rank of matrix A is %d.", rank);fflush(stdout);
    }

  }

  // =================================================================================================

  return long(rank);
}

long lapack_solver::d_least_square(long ls_method, double ls_rcond, long row, long col, double *a, double *b) {

  m    = row;
  n    = col;
  nrhs = 1;
  lda  = n;
  ldb  = nrhs;

  //condition ? value_if_true : value_if_false
  int min_order = m<n ? m : n;

  double* s;
  lapack_int rank;

  // =================================================================================================

  /* This only works for full-rank matrices. */

  /* Uses QR or LQ factorization to solve a overdetermined or underdetermined linear system with full rank matrix. */

  // char trans
  // Must be 'N', 'T', or 'C'.
  // If trans = 'N', the linear system involves matrix A;
  // If trans = 'T', the linear system involves the transposed matrix AT (for real flavors only);
  // If trans = 'C', the linear system involves the conjugate-transposed matrix AH (for complex flavors only).

  //char trans = 'N';

  //info = LAPACKE_zgels( LAPACK_ROW_MAJOR, trans, m, n, nrhs, (lapack_complex_double*) a, lda, (lapack_complex_double*) b, ldb);

  // a
  // On exit, overwritten by the factorization data as follows:
  // if m¡Ýn, array a contains the details of the QR factorization of the matrix A as returned by ?geqrf;
  // if m<n, array a contains the details of the LQ factorization of the matrix A as returned by ?gelqf.

  // b
  // If info = 0, b overwritten by the solution vectors, stored columnwise:
  //   if trans = 'N' and m¡Ýn, rows 1 to n of b contain the least squares solution vectors; the residual sum of squares for the solution in each column is given by the sum of squares of modulus of elements n+1 to m in that column;
  //   if trans = 'N' and m<n, rows 1 to n of b contain the minimum norm solution vectors;
  //   if trans = 'T' or 'C' and m¡Ýn, rows 1 to m of b contain the minimum norm solution vectors;
  //   if trans = 'T' or 'C' and m<n, rows 1 to m of b contain the least squares solution vectors; the residual sum of squares for the solution in each column is given by the sum of squares of modulus of elements m+1 to n in that column.

  // =================================================================================================

  /* Computes the minimum-norm solution to a linear least squares problem using the singular value decomposition of A. */

  if (ls_method == 1) {

    // double* s
    // Array, size at least max(1, min(m, n)). The singular values of A in decreasing order. The condition number of A in the 2-norm is
    // k2(A) = s(1)/ s(min(m, n)).
    s = new double[min_order];

    // double rcond
    // rcond is used to determine the effective rank of A. Singular values s(i) ¡Ü rcond *s(1) are treated as zero.
    // If rcond < 0, machine precision is used instead.
    // double rcond = - 1E-16;

    // lapack_int* rank
    // The effective rank of A, that is, the number of singular values which are greater than rcond *s(1).
    // lapack_int rank;

    info = LAPACKE_dgelss( LAPACK_ROW_MAJOR, m, n, nrhs, (double*) a, lda, (double*) b, ldb, s, ls_rcond, &rank );

    if( info != 0 ) {
      printf( "The least square solution failed. info = %d\n", info );fflush(stdout);
      exit( 1 );
    }
    else {
      printf( "\n\tThe       rank       of matrix A is %d.", rank);fflush(stdout);
      printf( "\n\tThe condition number of matrix A is %g.", s[0]/s[min_order-1]);fflush(stdout);
    }

  }

  // =================================================================================================

  /* Computes the minimum-norm solution to a linear least squares problem using a complete orthogonal factorization of A. */

  else if (ls_method == 2) {

    // lapack_int* jpvt
    // Array, size at least max(1, n).
    // On entry, if jpvt[i - 1]¡Ù 0, the i-th column of A is permuted to the front of AP, otherwise the i-th column of A is a free column.
    // On exit, if jpvt[i - 1]= k, then the i-th column of AP was the k-th column of A.
    lapack_int* jpvt; jpvt = new lapack_int[n]; for (int ii = 0; ii < n; ++ ii) jpvt[ii] = 0;

    // double rcond
    // rcond is used to determine the effective rank of A, which is defined as the order of the largest leading triangular submatrix R11 in the QR factorization with pivoting of A, whose estimated condition number < 1/rcond.
    // double rcond = 1E-4; //std::numeric_limits<double>::denorm_min();

    // lapack_int* rank
    // The effective rank of A, that is, the order of the submatrix R11.
    // This is the same as the order of the submatrix T11 in the complete orthogonal factorization of A.
    // lapack_int rank;

    info = LAPACKE_dgelsy( LAPACK_ROW_MAJOR, m, n, nrhs, (double*) a, lda, (double*) b, ldb, jpvt, ls_rcond, &rank );

    delete []jpvt;

    if( info != 0 ) {
      printf( "The least square solution failed. info = %d\n", info );fflush(stdout);
      exit( 1 );
    }
    else {
      printf( "\n\tThe rank of matrix A is %d.", rank);fflush(stdout);
    }

  }

  // =================================================================================================

  return long(rank);
}

double lapack_solver::d_residual(long row, long col, double *a, double *b, double *x) { // Ax-b
  // CBLAS_TRANSPOSE transa
  // Specifies the form of op(A) used in the matrix multiplication:
  //  if transa=CblasNoTrans, then op(A) = A;
  //  if transa=CblasTrans, then op(A) = AT;
  //  if transa=CblasConjTrans, then op(A) = AH.
  CBLAS_TRANSPOSE transa = CblasNoTrans;

  double alpha =  1.0;
  double beta  = -1.0;

  std::vector<double> y; y.resize(row);
  for (int ii = 0; ii < row; ++ ii) y[ii] = b[ii];

  // y := alpha*A*x + beta*y
  cblas_dgemv ( CblasRowMajor, transa, row, col, alpha, a, col, x, 1, beta, y.data(), 1);

  double res = 0.0, den = 0.0;
  for (int ii = 0; ii < row; ++ ii) { res += y[ii]*y[ii]; den += b[ii]*b[ii];}
  res = sqrt(res/den);

  printf( "\n\tThe residual of the solution is %g.", res);fflush(stdout);
  return res;
}

double lapack_solver::d_residual2(long row, long col, double *a, double *b, double *x) { // Ax-Bx
  // CBLAS_TRANSPOSE transa
  // Specifies the form of op(A) used in the matrix multiplication:
  //  if transa=CblasNoTrans, then op(A) = A;
  //  if transa=CblasTrans, then op(A) = AT;
  //  if transa=CblasConjTrans, then op(A) = AH.
  CBLAS_TRANSPOSE transa = CblasNoTrans;

  double alpha =  1.0;
  double beta  =  0.0;

  std::vector<double> c; c.resize(row);
  for (int ii = 0; ii < row; ++ ii) c[ii] = 0.0;

  // c := alpha*A*x + beta*c = Bx
  cblas_dgemv ( CblasRowMajor, transa, row, col, alpha, b, col, x, 1, beta, c.data(), 1);

  std::vector<double> y; y.resize(row);
  for (int ii = 0; ii < row; ++ ii) y[ii] = c[ii];

  beta  = -1.0;
  // y := alpha*A*x + beta*y = Ax - Bx
  cblas_dgemv ( CblasRowMajor, transa, row, col, alpha, a, col, x, 1, beta, y.data(), 1);

  double res = 0.0, den = 0.0;
  for (int ii = 0; ii < row; ++ ii) { res += y[ii]*y[ii]; den += c[ii]*c[ii];}
  res = sqrt(res/den);

  printf( "\n\tThe residual of the solution is %g.", res);fflush(stdout);
  return res;
}

double lapack_solver::z_residual(long row, long col, std::complex<double> *a, std::complex<double> *b, std::complex<double> *x) {
  // CBLAS_TRANSPOSE transa
  // Specifies the form of op(A) used in the matrix multiplication:
  //  if transa=CblasNoTrans, then op(A) = A;
  //  if transa=CblasTrans, then op(A) = AT;
  //  if transa=CblasConjTrans, then op(A) = AH.
  CBLAS_TRANSPOSE transa = CblasNoTrans;

  double alpha =  1.0;
  double beta  =  0.0; //-1.0;

  std::vector<std::complex<double> > y; y.resize(row);
  //for (int ii = 0; ii < row; ++ ii) y[ii] = b[ii];

  // y := alpha*A*x + beta*y
  cblas_zgemv ( CblasRowMajor, transa, row, col, &alpha, a, col, x, 1, &beta, y.data(), 1);
  for (int ii = 0; ii < row; ++ ii) y[ii] -= b[ii];

  double res = 0.0, den = 0.0, ner = 0.0;
  for (int ii = 0; ii < row; ++ ii) { ner += std::norm(y[ii]); den += std::norm(b[ii]); }
  res = std::sqrt(ner/den);

  printf("\n\tThe residual of the solution is sqrt( %g / %g ) = %g.", ner, den, res); fflush(stdout);
  return res;
}

void lapack_solver::norm_solve(long row, long col, std::complex<double> *a, std::complex<double> *b) {

  m    = row;
  n    = col;
  nrhs = 1;
  lda  = n;
  ldb  = nrhs;

  /* Computes a matrix-matrix product with general matrices. */

  // C := alpha*op(A)*op(B) + beta*C
  //   where:
  //     op(X) is one of op(X) = X, or op(X) = XT, or op(X) = XH,
  //     alpha and beta are scalars,
  //   A, B and C are matrices:
  //     op(A) is an m-by-k matrix,
  //     op(B) is a k-by-n matrix,
  //     C is an m-by-n matrix.

  // CBLAS_TRANSPOSE transa
  // Specifies the form of op(A) used in the matrix multiplication:
  //  if transa=CblasNoTrans, then op(A) = A;
  //  if transa=CblasTrans, then op(A) = AT;
  //  if transa=CblasConjTrans, then op(A) = AH.
  CBLAS_TRANSPOSE transa = CblasConjTrans;

  // CBLAS_TRANSPOSE transb
  // Specifies the form of op(B) used in the matrix multiplication:
  //  if transb=CblasNoTrans, then op(B) = B;
  //  if transb=CblasTrans, then op(B) = BT;
  //  if transb=CblasConjTrans, then op(B) = BH.
  CBLAS_TRANSPOSE transb = CblasNoTrans;

  double alpha = 1.0;
  double beta  = 0.0;

  std::complex<double> *c; c = new std::complex<double>[n*n]; for (int ii = 0; ii < n*n; ++ii ) c[ii] = std::complex<double>(0.0,0.0);
  std::complex<double> *y; y = new std::complex<double>[n];   for (int ii = 0; ii < n;   ++ii ) y[ii] = std::complex<double>(0.0,0.0);

  printf("\nmatrix-matrix product.\n");fflush(stdout);

  cblas_zgemm ( CblasRowMajor, transa, transb, n, n, m, &alpha, a, n, a, n, &beta, c, n);

  printf("\nmatrix-matrix product finished.\n");fflush(stdout);

  printf("\nmatrix-vector product.\n");fflush(stdout);

  // y := alpha*A*x + beta*y
  cblas_zgemv ( CblasRowMajor, transa, m, n, &alpha, a, n, b, 1, &beta, y, 1);

  printf("\nmatrix-vector product finished.\n");fflush(stdout);

  printf("\nnorm matrix solution.\n");fflush(stdout);

  this->solve(n, c, y);

  printf("\nnorm matrix solution finished.\n");fflush(stdout);

  for (int ii = 0; ii < n; ++ii ) b[ii] = y[ii];

  delete []c;
  delete []y;
}


void lapack_solver::solve(lapack_int dof, std::complex<double> *a, std::complex<double> *b) {

  n    = dof;
  nrhs = 1;
  lda  = dof;
  ldb  = nrhs;
  /* Local arrays */
  std::vector<lapack_int> ipiv;
  ipiv.resize(n);
  /* Solve the equations A*X = B */

  // Symmetric Matrix Solver
  //info = LAPACKE_zsysv( LAPACK_ROW_MAJOR, 'U', n, nrhs, (MKL_Complex16*)a, lda, ipiv.data(),
  //                      (MKL_Complex16*)b, ldb );

  // General Matrix Solver
  info = LAPACKE_zgesv( LAPACK_ROW_MAJOR, n, nrhs, (MKL_Complex16*)a, lda, ipiv.data(),
                        (MKL_Complex16*)b, ldb );

  /* Check for the exact singularity */
  if( info > 0 ) {
    printf( "The element of the diagonal factor " );fflush(stdout);
    printf( "D(%i,%i) is zero, so that D is singular;\n", info, info );fflush(stdout);
    printf( "the solution could not be computed.\n" );fflush(stdout);
    exit( 1 );
  }
  else {
    printf( "\nMatrix solution completed.\n" );fflush(stdout);
  }
}


void lapack_solver::singularValue(long row, long col, long sml, std::complex<double> *a, double *s) {

  m = row;
  n = col;
  lda = n;
  long ldu = m, ldvt = n;

  //sml = m<n ? m : n;
  std::vector<double> superb; superb.resize(sml-1);
  std::vector<std::complex<double> > u, vt; //u.resize(m*m); vt.resize(n*n);
  u.resize(1); vt.resize(1);

  info = LAPACKE_zgesvd( LAPACK_ROW_MAJOR, 'N', 'N', m, n, (MKL_Complex16*)a, lda, s,
                         (MKL_Complex16*)u.data(), ldu, (MKL_Complex16*)vt.data(), ldvt, superb.data() );

  /* Check for the exact singularity */
  if( info != 0 ) {
    printf( "The singular value decomposition failed. info = %d\n", info );fflush(stdout);
    exit( 1 );
  }
  else {

    //for (long ii = 0; ii < sml; ++ ii) {
    //  printf("\ns[%d] = %e", ii,s[ii]);
    //}

    printf( "\nSingular value decomposition completed.\n" );fflush(stdout);
  }
}



void lapack_solver::conditionNumber(long dof, std::complex<double> *a, double freq) {

  n = dof;
  lda = n;
  long ldu = n, ldvt = n;

  std::vector<double> s;                    s.resize(n);
  std::vector<double> superb;               superb.resize(n-1);
  std::vector<std::complex<double> > u, vt; u.resize(n*n); vt.resize(n*n);

  //lapack_int  LAPACKE_zgesvd (long matrix_layout, char jobu, char jobvt, lapack_int m, lapack_int n,
  //                            lapack_complex_double *a, lapack_int lda, double *s,
  //                            lapack_complex_double *u, lapack_int ldu, lapack_complex_double *vt, lapack_int ldvt,
  //                            double *superb)

  //info = LAPACKE_zgesvd( LAPACK_ROW_MAJOR, 'A', 'A', n, n, (MKL_Complex16*)a, lda, s.data(),
  //                       u.data(), ldu, vt.data(), ldvt, superb.data() );

  info = LAPACKE_zgesvd( LAPACK_ROW_MAJOR, 'N', 'N', n, n, (MKL_Complex16*)a, lda, s.data(),
                         (MKL_Complex16*)u.data(), ldu, (MKL_Complex16*)vt.data(), ldvt, superb.data() );

  std::cout <<  std::scientific << std::setprecision(16) <<  "\nFrequency = " << freq << "\tCondition Number = " << std::scientific << s[0]/s[n-1] << std::endl << std::endl;

  //exit(0);

}

void lapack_solver::writeMfile(lapack_int dof, std::complex<double> *a, double freq, std::string fileName)
{
  std::string suff = ".m";
  long fileNameSize = fileName.size();
  if (fileNameSize > 2 && fileName.substr(fileNameSize - 2) == ".m") {fileName.pop_back(); fileName.pop_back();}
  std::string otFileName = fileName + suff;

  std::ofstream ofs(otFileName.c_str(), std::ios_base::out);

  if (!ofs.is_open()) {
    std::cout << "Error: cannot write " << otFileName << std::endl;
    exit(1);
  }

  lapack_int ii, jj;
  double re, im;
  std::string sign;

  ofs << std::scientific << std::setprecision(16) << "freq = " << freq << std::endl;
  ofs << fileName << "_mat = [" << std::endl;
  for (ii = 0; ii < dof-1; ++ ii) {
    for (jj = 0; jj < dof-1; ++ jj) {
      re = std::real(a[ii*dof+jj]);
      im = std::imag(a[ii*dof+jj]);
      if   ( im > 0.0 ) sign = "+";
      else { im = -im;  sign = "-"; }
      ofs << std::scientific << std::setprecision(16) << re << sign << im << "i, ";
    }
    re = std::real(a[ii*dof+jj]);
    im = std::imag(a[ii*dof+jj]);
    if   ( im > 0.0 ) sign = "+";
    else { im = -im;  sign = "-"; }
    ofs << std::scientific << std::setprecision(16) << re << sign << im << "i;" << std::endl;
  }
  for (jj = 0; jj < dof-1; ++ jj) {
    re = std::real(a[ii*dof+jj]);
    im = std::imag(a[ii*dof+jj]);
    if   ( im > 0.0 ) sign = "+";
    else { im = -im;  sign = "-"; }
    ofs << std::scientific << std::setprecision(16) << re << sign << im << "i, ";
  }
  re = std::real(a[ii*dof+jj]);
  im = std::imag(a[ii*dof+jj]);
  if   ( im > 0.0 ) sign = "+";
  else { im = -im;  sign = "-"; }
  ofs << std::scientific << std::setprecision(16) << re << sign << im << "i ];" << std::endl;

  ofs.close();
}



