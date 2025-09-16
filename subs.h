#pragma once
#ifndef __SUBS__
#define __SUBS__
#include <complex>
#include <cmath>
#include <fstream>
#include <vector>
#include <stddef.h>
#include <set>
#include <algorithm>
#include "env_vars.h"
#include "tinymat.h"
#include "tinyvec.h"

void matrix_inv(nym::Matrix<double, 3, 3> &a, double &det_a, nym::Matrix<double, 3, 3> &inv_a);
void MVP(long row, long col, std::complex<double> *mat, std::complex<double> *vIpt, std::complex<double> *vOpt);
void MMP(long row1, long col1, double *mat1, bool noHessian1,
         long row2, long col2, double *mat2, bool noHessian2,
         double *matOpt);
void MMP(long row1, long col1, std::complex<double> *mat1, bool noHessian1,
         long row2, long col2, std::complex<double> *mat2, bool noHessian2,
         std::complex<double> *matOpt);
void MMP(long row1, long col1, std::complex<double> *mat1, bool noHessian1,
         long row2, long col2,              double  *mat2, bool noHessian2,
         std::complex<double> *matOpt);
void MMP(long row1, long col1,              double  *mat1, bool noHessian1,
         long row2, long col2, std::complex<double> *mat2, bool noHessian2,
         std::complex<double> *matOpt);
std::string to_string(const long x);

template<class T>
void float_matrix_bin(std::string file, std::complex<T> *data, long m, long n)
{
  std::ofstream ofs(file.c_str(),std::ios::out | std::ios::binary);
  if (!ofs.is_open()) {
    std::cout << "ERROR: cannot open mat.dat" << std::endl;
    exit(1);
  }

  std::vector<double> ar, ai;
  ar.reserve(m*n);
  ai.reserve(m*n);
  for (long i = 0; i < m; ++i) {
    for (long j = 0; j < n; ++j) {
      ar.push_back(data[i*n+j].real());
      ai.push_back(data[i*n+j].imag());
    }
  }
  ofs.write((char *)&m,sizeof(long));
  ofs.write((char *)&n,sizeof(long));
  ofs.write((char *)ar.data(),m*n*sizeof(double));
  ofs.write((char *)ai.data(),m*n*sizeof(double));
  ofs.close();
}

// c++ already have a tuple class
template <class _ty>
struct tuplez {
  _ty x, y;  // first is min, 2nd is max
  tuplez(const _ty x, const _ty y) {
    if (x<y) {
      this->x = x;
      this->y = y;
    } else {
      this->x = y;
      this->y = x;
    }
  }

  tuplez(const tuplez & rhs) {
    this->x = rhs.x;
    this->y = rhs.y;
  }

  bool operator==(const tuplez & rhs) const {
    return ((x==rhs.x) && (y==rhs.y));
  }

  bool operator<(const tuplez & rhs) const {
    if (x<rhs.x) return true;
    else if (x>rhs.x) return false;
    else {  // x = rhs.x
      if (y<rhs.y) return true;
      else return false;
    }
  }
};

template <class _ty>
struct triple_s {
  _ty x, y, z;
  triple_s(const _ty x, const _ty y, const _ty z) {
    this->x = getx(x,y,z);
    this->z = getz(x,y,z);
    this->y = x+y+z-(this->x)-(this->z);
  }

  triple_s(const nym::Vector<_ty, 3> & tr) {
    this->x = getx(tr(0), tr(1), tr(2));
    this->z = getz(tr(0), tr(1), tr(2));
    this->y = sum(tr) - (this->x) - (this->z);
  }

  bool operator==(const triple_s & rhs) const {
    return ((x == rhs.x) && (y == rhs.y) && (z == rhs.z));
  }

  _ty getx(const _ty px, const _ty py, const _ty pz) { return std::min(std::min(px, py), pz); }
  _ty getz(const _ty px, const _ty py, const _ty pz) { return std::max(std::max(px, py), pz); }
  _ty gety(const _ty px, const _ty py, const _ty pz) { return px+py+pz-getx(px,py,pz)-getz(px,py,pz); }

  bool operator<(const triple_s & rhs) const {
    if (x<rhs.x) return true;
    else if (x>rhs.x) return false;
    else {  // x = rhs.x
      if (y<rhs.y) return true;
      else if (y>rhs.y) return false;
      else { // y = rhs.y
        if (z < rhs.z) return true;
        else return false;
      }
    }
  }

  void print()
  {
    std::cout << x << ", " << y << ", " << z << std::endl;
  }
};

template<class T>
void mat_vec(nym::Array<T,2> &A, nym::Array<T,1> &x, nym::Array<T,1> &y)
{
  long m = A.extent(0);
  long n = A.extent(1);
  if (n != x.extent(0)) {
    printf("error rank...x\n");
  }

  if (m != y.extent(0)) {
    printf("error rank...y\n");
  }

  for (long i=0; i<m; ++i) {
    y(i) = 0;
    for (long j=0; j<n; ++j) {
      y(i) += A(i,j) * x(j);
    }
  }
}

template <class _Myt>
void GaussianElimination(nym::Array<_Myt,2> & m,  nym::Array<_Myt,1> & b)
{
  long i, j, k;
  _Myt temp;
  const long N = m.extent(0);

  for(k=0;k<N;k++) {
    for(i=k+1;i<N;i++) {
      temp = m(i,k) / m(k,k);
      for(j=k+1;j<N;j++) m(i,j) -= temp * m(k,j);
      b(i) -= temp*b(k);
    }
  }

  for(i=N-1;i>=0;i--) {
    for(j=N-1;j>i;j--) b(i) -= b(j) * m(i,j);
    b(i) /= m(i,i);
  }
}

// calculate 3 unit vectors: hat_theta, hat_phi, hat_r in spherical coordinates for a given theta and phi
template <class _ty>
void unit_vectors_sph(const _ty theta, const _ty phi, nym::Vector<_ty, 3> &theta_hat,
                      nym::Vector<_ty, 3> &phi_hat, nym::Vector<_ty, 3> &r_hat)
{
  const _ty sin_theta = sin(theta), cos_theta = cos(theta), sin_phi = sin(phi), cos_phi = cos(phi);
  theta_hat = cos_theta*cos_phi, cos_theta*sin_phi, -sin_theta;
  phi_hat = -sin_phi, cos_phi, 0.0;
  r_hat = sin_theta*cos_phi, sin_theta*sin_phi, cos_theta;
}

// from C array to TinyVector
template <class _ty>
inline nym::Vector<_ty, 3> retrive_coords(const _ty *coords)
{
  nym::Vector<_ty, 3> r;
  r = coords[0], coords[1], coords[2];
  return r;
}

// if row or col value == -1, it means it is not a dof. just skip it.
template <class _ty>
void fill___(const long n, _ty *row, _ty *col,std::vector<std::set<_ty> > &spt)
{
  for (long i = 0; i != n; ++i) {
    const _ty row_val = row[i];
    if (row_val == -1) continue;
    for (long j = 0; j != n; ++j) {
      const _ty col_val = col[j];
      if (col_val == -1) continue;
#ifdef __SYMM_UP_TRI__
      if (row_val > col_val) continue;
#endif
      spt[row_val].insert(col_val);
    }
  }
}

template<class _ty1>
_ty1 crs_idx(_ty1 row, _ty1 col, _ty1 *ia, _ty1 *ja)
{
  typename std::vector<_ty1>::pointer lower = std::lower_bound(&ja[ia[row]],&ja[ia[row+1]],col);
  if (std::distance(ja,lower) < 0) std::cout << "error: nagtive distance" << std::endl;
  return std::distance(ja,lower);
}

template<class _ty1, class _ty2>
void push_data_(const long *n, _ty1 *row, _ty1 *col, _ty2 *x,std::vector<_ty1> &ia, std::vector<_ty1> &ja,std::vector<_ty2> &mata)
{
  for (long i=0; i!=(*n); ++i) {
    const _ty1 row_val = row[i];
    if (row_val==-1) continue;
    for (long j=0; j!=(*n); ++j) {
      const _ty1 col_val = col[j];
      if (col_val==-1) continue;
#ifdef __SYMM_UP_TRI__
      if (row_val > col_val) continue;
#endif
      #pragma omp critical
      mata[crs_idx(row_val,col_val,ia.data(),ja.data())] += x[i*(*n)+j];
    }
  }
}

template <class _ty1, class _ty2>
void show___(std::vector<std::set<_ty1> > &spt,std::vector<_ty1> &my_ia, std::vector<_ty1> &my_ja, std::vector<std::complex<_ty2> > &mat_a)
{
  std::vector<_ty1>().swap(my_ia);   // clear x reallocating
  std::vector<_ty1>().swap(my_ja);
  std::vector<std::complex<_ty2> >().swap(mat_a);

  my_ia.reserve(spt.size()+1);
  my_ia.push_back(0);

  long num_nonzeros = 0;
  //for(std::vector<std::set<_ty1> >::iterator s=spt.begin(),se=spt.end(); s!=se; ++s) {
  for(auto s=spt.begin(),se=spt.end(); s!=se; ++s) {
    num_nonzeros += s->size();
  }

  my_ja.reserve(num_nonzeros);

  num_nonzeros = 0;
  //for(std::vector<std::set<_ty1> >::iterator s=spt.begin(),se=spt.end(); s!=se; ++s) {
  for(auto s=spt.begin(),se=spt.end(); s!=se; ++s) {
    if (s->size()>0) {
      num_nonzeros += s->size();
      my_ia.push_back(num_nonzeros);
      my_ja.insert(my_ja.end(),s->begin(),s->end());
    }
  }

  //std::cout << "Nonzero elements: " << num_nonzeros << std::endl;
  //mat_a.resize(num_nonzeros);
  mat_a.assign(num_nonzeros,ZZERO);
}
/* template <class _ty1, class _ty2>
void show___(std::vector<std::set<long> > &spt,std::vector<_ty1> &my_ia, std::vector<_ty1> &my_ja, std::vector<std::complex<_ty2> > &mat_a)
{
 std::vector<_ty1>().swap(my_ia);   // clear x
 std::vector<_ty1>().swap(my_ja);

 my_ia.reserve(spt.size());
 my_ia.push_back(0);
 long num_nonzeros = 0;
 for(std::vector<std::set<long> >::iterator s=spt.begin(),se=spt.end(); s!=se; ++s) {
   num_nonzeros += s->size();
 }

 my_ja.reserve(num_nonzeros);

 num_nonzeros = 0;
 for(std::vector<std::set<long> >::iterator s=spt.begin(),se=spt.end(); s!=se; ++s) {
   num_nonzeros += s->size();
   my_ia.push_back(num_nonzeros);
   my_ja.insert(my_ja.end(),s->begin(),s->end());
 }

 std::cout << "Nonzero elements: " << num_nonzeros << std::endl;
 mat_a.resize(num_nonzeros);
}
*/


// if row or col value == -1, it means it is not a dof. just skip it.
template <class _ty>
void fill___(const long m, const long n, _ty *row, _ty *col,std::vector<std::set<_ty> > &spt)
{
  for (long i = 0; i != m; ++i) {
    const _ty row_val = row[i];
    if (row_val == -1) continue;
    for (long j = 0; j != n; ++j) {
      const _ty col_val = col[j];
      if (col_val == -1) continue;
#ifdef __SYMM_UP_TRI__
      if (row_val > col_val) continue;
#endif
      spt[row_val].insert(col_val);
    }
  }
}
template <class _ty>
void fill_nonsymm(const _ty m, const _ty n, _ty *row, _ty *col,std::vector<std::set<_ty> > &spt)
{
  for (long i = 0; i != m; ++i) {
    const long row_val = row[i];
    if (row_val == -1) continue;
    for (long j = 0; j != n; ++j) {
      const long col_val = col[j];
      if (col_val == -1) continue;
      spt[row_val].insert(col_val);
    }
  }
}

template<class _ty>
void push_data_nonsymm_(const long m, const long n, long *row, long *col, _ty *x,std::vector<long> &ia, std::vector<long> &ja,std::vector<_ty > &mata)
{
  for (long i=0; i!=m; ++i) {
    const long row_val = row[i];
    if (row_val==-1) continue;
    for (long j=0; j!=n; ++j) {
      const long col_val = col[j];
      if (col_val==-1) continue;
      mata[crs_idx(row_val,col_val,ia.data(),ja.data())] += x[i*n+j];
    }
  }
}
template<class _ty1, class _ty2>
void push_data_(const long m, const long n, _ty1 *row, _ty1 *col, _ty2 *x,std::vector<_ty1> &ia, std::vector<_ty1> &ja,std::vector<_ty2> &mata)
{
  for (long i=0; i!=m; ++i) {
    const _ty1 row_val = row[i];
    if (row_val==-1) continue;
    for (long j=0; j!=n; ++j) {
      const _ty1 col_val = col[j];
      if (col_val==-1) continue;
#ifdef __SYMM_UP_TRI__
      if (row_val > col_val) continue;
#endif
      #pragma omp critical
      mata[crs_idx(row_val,col_val,ia.data(),ja.data())] += x[i*n+j];
    }
  }
}
template<class _ty1, class _ty2>
void push_data_(const long m, _ty1 *row, _ty2 *x,std::vector<_ty2> &rhs)
{
  for (long i=0; i!=m; ++i) {
    const _ty1 row_val = row[i];
    if (row_val==-1) continue;
    #pragma omp critical
    rhs[row_val] += x[i];
  }
}
template<class _ty1, class _ty2>
void push_data_(const long m, _ty1 *row, _ty2 *x, _ty2 *rhs)
{
  for (long i=0; i!=m; ++i) {
    const _ty1 row_val = row[i];
    if (row_val==-1) continue;
    #pragma omp critical
    rhs[row_val] += x[i];
  }
}
template<class _ty1, class _ty2>
void push_data_(const long colNum, const long m, const long n, _ty1 *row, _ty1 *col, _ty2 *x,std::vector<_ty2> &mata)
{
  for (long i=0; i!=m; ++i) {
    const _ty1 row_val = row[i];
    if (row_val==-1) continue;
    for (long j=0; j!=n; ++j) {
      const _ty1 col_val = col[j];
      if (col_val==-1) continue;
#ifdef __SYMM_UP_TRI__
      if (row_val > col_val) continue;
#endif
      #pragma omp critical
      mata[row_val*colNum+col_val] += x[i*n+j];
    }
  }
}

template<class _ty1, class _ty2>
void push_data_(const long colNum, const long m, const long n, _ty1 *row, _ty1 *col, _ty2 *x, _ty2 *mata)
{
  for (long i=0; i!=m; ++i) {
    const _ty1 row_val = row[i];
    if (row_val==-1) continue;
    for (long j=0; j!=n; ++j) {
      const _ty1 col_val = col[j];
      if (col_val==-1) continue;
#ifdef __SYMM_UP_TRI__
      if (row_val > col_val) continue;
#endif
      #pragma omp critical
      mata[row_val*colNum+col_val] += x[i*n+j];
    }
  }
}

template<class _ty1, class _ty2>
void push_data_nonsymm(const long colNum, const long m, const long n, _ty1 *row, _ty1 *col, _ty2 *x, _ty2 *mata)
{
  for (long i=0; i!=m; ++i) {
    const _ty1 row_val = row[i];
    if (row_val==-1) continue;
    for (long j=0; j!=n; ++j) {
      const _ty1 col_val = col[j];
      if (col_val==-1) continue;
      #pragma omp critical
      mata[row_val*colNum+col_val] += x[i*n+j];
    }
  }
}

#endif
