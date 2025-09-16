#include <string>
#include <complex>
#include <cmath>
#include <fstream>
#include <algorithm>
#include <vector>
#include "env_vars.h"
#include "tinymat.h"
#include "tinyvec.h"
#include "subs.h"

void matrix_inv(nym::Matrix<double,3,3> & a, double &det_a, nym::Matrix<double,3,3> &inv_a)
{
  inv_a(0, 0) = a(1, 1)*a(2, 2) - a(1, 2)*a(2, 1);
  inv_a(0, 1) = a(0, 2)*a(2, 1) - a(0, 1)*a(2, 2);
  inv_a(0, 2) = a(0, 1)*a(1, 2) - a(0, 2)*a(1, 1);
  inv_a(1, 0) = a(1, 2)*a(2, 0) - a(1, 0)*a(2, 2);
  inv_a(1, 1) = a(0, 0)*a(2, 2) - a(0, 2)*a(2, 0);
  inv_a(1, 2) = a(0, 2)*a(1, 0) - a(0, 0)*a(1, 2);
  inv_a(2, 0) = a(1, 0)*a(2, 1) - a(1, 1)*a(2, 0);
  inv_a(2, 1) = a(0, 1)*a(2, 0) - a(0, 0)*a(2, 1);
  inv_a(2, 2) = a(0, 0)*a(1, 1) - a(0, 1)*a(1, 0);

  det_a = a(0, 0)*inv_a(0, 0) + a(0, 1)*inv_a(1, 0) + a(0, 2)*inv_a(2, 0);

  //det_a = fabs(det_a); // i use this previously, kdz-11/02/2014

  for (long i = 0; i < 3; ++i) {
    for (long j = 0; j < 3; ++j) {
      inv_a(i, j) /= det_a;
    }
  }

  det_a = fabs(det_a); // high-order basis tet
}

void MVP(long row, long col, std::complex<double> *mat, std::complex<double> *vIpt, std::complex<double> *vOpt)
{
  // this can be parallelized
  for (long ii=0; ii<row; ++ii) {
    vOpt[ii]=0.0;
    for (long jj=0; jj<col; ++jj) vOpt[ii]+=mat[ii*col+jj]*vIpt[jj];
  }
}

void MMP(long row1, long col1, double *mat1, bool noHessian1,
         long row2, long col2, double *mat2, bool noHessian2,
         double *matOpt)
{
  // this can be parallelized
  if (noHessian1) {// mat1 itself
    if (noHessian2) {// mat2 itself
      if (col1 != row2) {std::cout<<"\n\nMatrix dimensions must match (1).\n\n"; exit(0);}
      for (long ii=0; ii<row1; ++ii) {
        for (long jj=0; jj<col2; ++jj) {
          matOpt[ii*col2+jj]=0.0;
          for (long kk=0; kk<col1; ++kk) matOpt[ii*col2+jj]+=mat1[ii*col1+kk]*mat2[kk*col2+jj];
        }
      }
    }
    else { //(!noHessian2) mat2 Hessian
      if (col1 != col2) {std::cout<<"\n\nMatrix dimensions must match (2).\n\n"; exit(0);}
      for (long ii=0; ii<row1; ++ii) {
        for (long jj=0; jj<row2; ++jj) {
          matOpt[ii*row2+jj]=0.0;
          for (long kk=0; kk<col1; ++kk) matOpt[ii*row2+jj]+=mat1[ii*col1+kk]*mat2[jj*col2+kk];
        }
      }
    }
  }
  else { // (!noHessian1) mat1 Hessian
    if (noHessian2) {// mat2 itself
      if (row1 != row2) {std::cout<<"\n\nMatrix dimensions must match (3).\n\n"; exit(0);}
      for (long ii=0; ii<col1; ++ii) {
        for (long jj=0; jj<col2; ++jj) {
          matOpt[ii*col2+jj]=0.0;
          for (long kk=0; kk<row1; ++kk) matOpt[ii*col2+jj]+=mat1[kk*col1+ii]*mat2[kk*col2+jj];
        }
      }
    }
    else { //(!noHessian2) mat2 Hessian
      if (row1 != col2) {std::cout<<"\n\nMatrix dimensions must match (4).\n\n"; exit(0);}
      for (long ii=0; ii<col1; ++ii) {
        for (long jj=0; jj<row2; ++jj) {
          matOpt[ii*row2+jj]=0.0;
          for (long kk=0; kk<row1; ++kk) matOpt[ii*row2+jj]+=mat1[kk*col1+ii]*mat2[jj*col2+kk];
        }
      }
    }
  }
}

void MMP(long row1, long col1, std::complex<double> *mat1, bool noHessian1,
         long row2, long col2, std::complex<double> *mat2, bool noHessian2,
         std::complex<double> *matOpt)
{
  // this can be parallelized
  if (noHessian1) {// mat1 itself
    if (noHessian2) {// mat2 itself
      if (col1 != row2) {std::cout<<"\n\nMatrix dimensions must match (1).\n\n"; exit(0);}
      for (long ii=0; ii<row1; ++ii) {
        for (long jj=0; jj<col2; ++jj) {
          matOpt[ii*col2+jj]=ZZERO;
          for (long kk=0; kk<col1; ++kk) matOpt[ii*col2+jj]+=mat1[ii*col1+kk]*mat2[kk*col2+jj];
        }
      }
    }
    else { //(!noHessian2) mat2 Hessian
      if (col1 != col2) {std::cout<<"\n\nMatrix dimensions must match (2).\n\n"; exit(0);}
      for (long ii=0; ii<row1; ++ii) {
        for (long jj=0; jj<row2; ++jj) {
          matOpt[ii*row2+jj]=ZZERO;
          for (long kk=0; kk<col1; ++kk) matOpt[ii*row2+jj]+=mat1[ii*col1+kk]*std::conj(mat2[jj*col2+kk]);
        }
      }
    }
  }
  else { // (!noHessian1) mat1 Hessian
    if (noHessian2) {// mat2 itself
      if (row1 != row2) {std::cout<<"\n\nMatrix dimensions must match (3).\n\n"; exit(0);}
      for (long ii=0; ii<col1; ++ii) {
        for (long jj=0; jj<col2; ++jj) {
          matOpt[ii*col2+jj]=ZZERO;
          for (long kk=0; kk<row1; ++kk) matOpt[ii*col2+jj]+=std::conj(mat1[kk*col1+ii])*mat2[kk*col2+jj];
        }
      }
    }
    else { //(!noHessian2) mat2 Hessian
      if (row1 != col2) {std::cout<<"\n\nMatrix dimensions must match (4).\n\n"; exit(0);}
      for (long ii=0; ii<col1; ++ii) {
        for (long jj=0; jj<row2; ++jj) {
          matOpt[ii*row2+jj]=ZZERO;
          for (long kk=0; kk<row1; ++kk) matOpt[ii*row2+jj]+=std::conj(mat1[kk*col1+ii])*std::conj(mat2[jj*col2+kk]);
        }
      }
    }
  }
}

void MMP(long row1, long col1, std::complex<double> *mat1, bool noHessian1,
         long row2, long col2,              double  *mat2, bool noHessian2,
         std::complex<double> *matOpt)
{
  // this can be parallelized
  if (noHessian1) {// mat1 itself
    if (noHessian2) {// mat2 itself
      if (col1 != row2) {std::cout<<"\n\nMatrix dimensions must match (1).\n\n"; exit(0);}
      for (long ii=0; ii<row1; ++ii) {
        for (long jj=0; jj<col2; ++jj) {
          matOpt[ii*col2+jj]=ZZERO;
          for (long kk=0; kk<col1; ++kk) matOpt[ii*col2+jj]+=mat1[ii*col1+kk]*mat2[kk*col2+jj];
        }
      }
    }
    else { //(!noHessian2) mat2 Hessian
      if (col1 != col2) {std::cout<<"\n\nMatrix dimensions must match (2).\n\n"; exit(0);}
      for (long ii=0; ii<row1; ++ii) {
        for (long jj=0; jj<row2; ++jj) {
          matOpt[ii*row2+jj]=ZZERO;
          for (long kk=0; kk<col1; ++kk) matOpt[ii*row2+jj]+=mat1[ii*col1+kk]*mat2[jj*col2+kk];
        }
      }
    }
  }
  else { // (!noHessian1) mat1 Hessian
    if (noHessian2) {// mat2 itself
      if (row1 != row2) {std::cout<<"\n\nMatrix dimensions must match (3).\n\n"; exit(0);}
      for (long ii=0; ii<col1; ++ii) {
        for (long jj=0; jj<col2; ++jj) {
          matOpt[ii*col2+jj]=ZZERO;
          for (long kk=0; kk<row1; ++kk) matOpt[ii*col2+jj]+=std::conj(mat1[kk*col1+ii])*mat2[kk*col2+jj];
        }
      }
    }
    else { //(!noHessian2) mat2 Hessian
      if (row1 != col2) {std::cout<<"\n\nMatrix dimensions must match (4).\n\n"; exit(0);}
      for (long ii=0; ii<col1; ++ii) {
        for (long jj=0; jj<row2; ++jj) {
          matOpt[ii*row2+jj]=ZZERO;
          for (long kk=0; kk<row1; ++kk) matOpt[ii*row2+jj]+=std::conj(mat1[kk*col1+ii])*mat2[jj*col2+kk];
        }
      }
    }
  }
}

void MMP(long row1, long col1,              double  *mat1, bool noHessian1,
         long row2, long col2, std::complex<double> *mat2, bool noHessian2,
         std::complex<double> *matOpt)
{
  // this can be parallelized
  if (noHessian1) {// mat1 itself
    if (noHessian2) {// mat2 itself
      if (col1 != row2) {std::cout<<"\n\nMatrix dimensions must match (1).\n\n"; exit(0);}
      for (long ii=0; ii<row1; ++ii) {
        for (long jj=0; jj<col2; ++jj) {
          matOpt[ii*col2+jj]=ZZERO;
          for (long kk=0; kk<col1; ++kk) matOpt[ii*col2+jj]+=mat1[ii*col1+kk]*mat2[kk*col2+jj];
        }
      }
    }
    else { //(!noHessian2) mat2 Hessian
      if (col1 != col2) {std::cout<<"\n\nMatrix dimensions must match (2).\n\n"; exit(0);}
      for (long ii=0; ii<row1; ++ii) {
        for (long jj=0; jj<row2; ++jj) {
          matOpt[ii*row2+jj]=ZZERO;
          for (long kk=0; kk<col1; ++kk) matOpt[ii*row2+jj]+=mat1[ii*col1+kk]*std::conj(mat2[jj*col2+kk]);
        }
      }
    }
  }
  else { // (!noHessian1) mat1 Hessian
    if (noHessian2) {// mat2 itself
      if (row1 != row2) {std::cout<<"\n\nMatrix dimensions must match (3).\n\n"; exit(0);}
      for (long ii=0; ii<col1; ++ii) {
        for (long jj=0; jj<col2; ++jj) {
          matOpt[ii*col2+jj]=ZZERO;
          for (long kk=0; kk<row1; ++kk) matOpt[ii*col2+jj]+=mat1[kk*col1+ii]*mat2[kk*col2+jj];
        }
      }
    }
    else { //(!noHessian2) mat2 Hessian
      if (row1 != col2) {std::cout<<"\n\nMatrix dimensions must match (4).\n\n"; exit(0);}
      for (long ii=0; ii<col1; ++ii) {
        for (long jj=0; jj<row2; ++jj) {
          matOpt[ii*row2+jj]=ZZERO;
          for (long kk=0; kk<row1; ++kk) matOpt[ii*row2+jj]+=mat1[kk*col1+ii]*std::conj(mat2[jj*col2+kk]);
        }
      }
    }
  }
}

std::string to_string(const long x)
{
  std::ostringstream oss;
  oss << x;
  return oss.str();
}

#if 0

// c stype
// supports 0-based indexing
void spmv0(long *n, long *ia, long *ja, cpxd *a, cpxd *in, cpxd *out)
{
  char tran = 'N', uplo='U';
  //mkl_cspblas_zcsrgemv(&tran,n,(MKL_Complex16*)a,ia,ja,(MKL_Complex16 *)in,(MKL_Complex16 *)out);
  mkl_cspblas_zcsrsymv(&uplo,n,(MKL_Complex16*)a,ia,ja,(MKL_Complex16 *)in,(MKL_Complex16 *)out);
}



// file operation
// output to matlab, must used before transformed to fortran array.
template<class T>
void mat_bin(std::string file, std::vector<long> &my_ia, std::vector<long> &my_ja, std::vector<std::complex<T> > &mat_a)
{
  const long n = my_ia.size() - 1;
  std::ofstream ofs(file.c_str(),std::ios::out | std::ios::binary);
  if (!ofs.is_open()) {
    std::cout << "ERROR: cannot open mat.dat" << std::endl;
    exit(1);
  }

  long nnz = mat_a.size();
  std::vector<long> rows, cols;
  std::vector<double> ar, ai;
  rows.reserve(nnz);
  cols.reserve(nnz);
  ar.reserve(nnz);
  ai.reserve(nnz);
  for (long i = 0; i < n; ++i) {
    for (long j = my_ia[i]; j < my_ia[i + 1]; ++j) {
      rows.push_back(i+1);
      cols.push_back(my_ja[j] +1);
      ar.push_back(mat_a[j].real());
      ai.push_back(mat_a[j].imag());
    }
  }
  ofs.write((char *)&nnz,sizeof(long));
  ofs.write((char *)rows.data(),nnz*sizeof(long));
  ofs.write((char *)cols.data(),nnz*sizeof(long));
  ofs.write((char *)ar.data(),nnz*sizeof(double));
  ofs.write((char *)ai.data(),nnz*sizeof(double));
  ofs.close();
}

template<class T>
void get_col_of_sparse_mat(std::vector<long> &my_ia, std::vector<long> &my_ja, std::vector<std::complex<T> > &mat_a, long col, std::complex<T> *data)
{
  const long n = my_ia.size() - 1;
  for (long i = 0; i < n; ++i) {
    for (long j = my_ia[i]; j < my_ia[i + 1]; ++j) {
      if (col == my_ja[j]) {
        data[i] = mat_a[j];
        break;
      }
    }
  }
}

template<class T>
void sparse_matvec(std::vector<long> &my_ia, std::vector<long> &my_ja, std::vector<std::complex<T> > &mat_a, std::complex<T> *x,std::complex<T> *y)
{
  const long n = my_ia.size()-1; // have to minus 1
  for (long i = 0; i < n; ++i) {
    y[i] = std::complex<T>(0,0);
    for (long j = my_ia[i]; j < my_ia[i + 1]; ++j) {
      y[i] += mat_a[j]*x[my_ja[j]];
    }
  }
}

template<class T>
void get_row_of_sparse_mat(std::vector<long> &my_ia, std::vector<long> &my_ja, std::vector<std::complex<T> > &mat_a, long row, std::complex<T> *data)
{
  for (long j = my_ia[row]; j < my_ia[row + 1]; ++j) {
    data[my_ja[j]] = mat_a[j];
  }
}

template<class T>
void float_vec_bin(std::string file, std::complex<T> *data, long n)
{
  std::ofstream ofs(file.c_str(),std::ios::out | std::ios::binary);
  if (!ofs.is_open()) {
    std::cout << "ERROR: cannot open mat.dat" << std::endl;
    exit(1);
  }

  std::vector<double> ar, ai;
  ar.reserve(n);
  ai.reserve(n);
  for (long i = 0; i < n; ++i) {
    ar.push_back(data[i].real());
    ai.push_back(data[i].imag());
  }
  ofs.write((char *)&n,sizeof(long));
  ofs.write((char *)ar.data(),n*sizeof(double));
  ofs.write((char *)ai.data(),n*sizeof(double));
  ofs.close();
}

void int_vec_bin(std::string file, std::vector<long> &vec)
{
  const long n = vec.size();
  std::ofstream ofs(file.c_str(),std::ios::out | std::ios::binary);
  if (!ofs.is_open()) {
    std::cout << "ERROR: cannot open mat.dat" << std::endl;
    exit(1);
  }

  ofs.write((char *)&n,sizeof(long));
  ofs.write((char *)vec.data(),n*sizeof(long));
  ofs.close();
}

void test_identity()
{
  // test uninary
  std::cout << "check S11...." << std::endl;
  // S*S^H = I
  std::ofstream ofs1("uninary");
  for (long i=0; i<max_mode_num; ++i) {
    for (long j=0; j<max_mode_num; ++j) {
      std::complex<double> delta = ZZERO;
      for (long k=0; k<max_mode_num; ++k) {
        //delta += S11(i,k) * (S11(k,j));
        delta += S11(i,k) * conj(S11(k,j));
        //delta += S11(i,k) * conj(S11(j,k));
      }
      if (i==j) std::cout << i << '\t' << j << '\t' << delta << std::endl;
      if (i==j) ofs1 << std::fixed << std::setw(20) << i << std::setw(20) << real(delta) << std::endl;
    }
  }
  ofs1.close();
  std::cout << "done checking S11...." << std::endl;

}




///////////////////////////////////////////////////////////
//

#define cpxd std::complex<double>

extern "C" {
  void zgemv_(char *, long *, long *, cpxd *, cpxd *, long *, cpxd *, long *, cpxd *, cpxd *, long *);
  void drive_zgmres_(const long *n, const long *nloc, const long *m, const long *lwork, std::complex<double> *work,
                     long *irc, long *icntl, double *cntl, long *info, double *rinfo);
}


std::cout << "come to gmres" << std::endl;
std::vector<long> icntl(8,0), irc(5), info(3);
std::vector<double> cntl(5,0), rinfo(2);

// left pre gives very inaccurate results
icntl[0] = 6;
icntl[1] = 6;
icntl[2] = 6;
icntl[3] = 0; // preconditioner location (1), 0 no preconditioner
icntl[4] = 0; // orthogonalization scheme
icntl[5] = 0; // initial guess, use supplied initial guess
icntl[6] = 1000; // Maximum number of iterations
icntl[7] = 1; // residual calculation strategy at restart
cntl[0] = 1.0e-6;

// Reverse communication implementation
long lwork, n = num_dofs, m =100;

if ( icntl[4] == 0 || icntl[4] == 1 ) {
  if ( icntl[7] == 1 ) lwork = m*m + m*(n+5) + 5*n+2;
  if ( icntl[7] == 0 ) lwork = m*m + m*(n+5) + 6*n+2;
} else if ( icntl[4] == 2 || icntl[4] == 3 ) {
  if ( icntl[7] == 1 ) lwork = m*m + m*(n+5) + 5*n+m+1;
  if ( icntl[7] == 0 ) lwork = m*m + m*(n+5) + 6*n+m+1;
}
std::vector<std::complex<double> > work(lwork);  // maybe work do not need to set 0
for(long i=0; i<n; ++i) work[n+i] = rhs[i]; // right hand side

// this piece of code is to record time for 1 matrix-vector product
long iteg =1;
char tran = 'C';
std::complex<double> ZERO(0.0e0, 0.0e0), ONE(1.0e0, 0.0e0);
for (long jobDone = 0; jobDone==0; ) {
  long mm=m,nn = n;
  drive_zgmres_(&nn, &n, &mm, &lwork, work.data(),irc.data(), icntl.data(), cntl.data(), info.data(), rinfo.data());
  long colx=irc[1],coly=irc[2],colz=irc[3],nbscal = irc[4];
  switch ( irc[0] ) {
    case 1:  // perform the matrix vector product
      spmv0(&n,ia.data(),ja.data(),mata.data(),&work[colx-1],&work[colz-1]);
      break;
    case 2:  // perform the left preconditioning: work(colz) <-- M^{-1} * work(colx)
      for (long i=0; i<n; ++i) work[colz+i-1] = work[colx+i-1]*diag[i];
      break;
    case 3:  // perform the right preconditioning
      for (long i=0; i<n; ++i) work[colz+i-1] = work[colx+i-1]*diag[i];
      break;
    case 4:  // perform the scalar product: work(colz) <-- work(colx) work(coly)
      zgemv_(&tran,&n,&nbscal,&ONE,&work[colx-1],&n, &work[coly-1],&iteg,&ZERO,&work[colz-1],&iteg);
      break;
    default:
      jobDone = 1;
  }
}
printf("%d %d %d\n",info[0],info[1],info[2]); // success, num iter, optimal workspace
printf("%g %g\n",rinfo[0],rinfo[1]); // success, num iter, optimal workspace
for(long i=0; i<n; ++i) sln[i] = work[i];





#endif
