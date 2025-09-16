#ifndef __ENVVARS__
#define __ENVVARS__

#include <sys/stat.h>
#include <iostream>
#include <cmath>
#include <string>
#include <fstream>
#include <memory.h>
#include <stddef.h>
#include <map>
#include <set>
#include <cstdio>
#include <omp.h>
#include <complex>
#include <vector>
#include <queue>
#include <algorithm>
#include <numeric>
#include <mkl.h>
#include <mkl_lapacke.h>
#include <mkl_spblas.h>
//#include "feast.h"
//#include "feast_dense.h"  // for feast dense interfaces
//#include "feast_banded.h" // for feast banded interfaces
//#include "feast_sparse.h" // for feast sparse interfaces

// use schur complement method or not
// MKL's Schur complement is very fast
// the complement is ill-conditioned. it is suggested use it with double precision
//#define __SCHUR__

// MKL uses upper triangular matrix
#define __SYMM_UP_TRI__

// Sparse Matrix Solver
//#define __UMFPACK__
#define __MKL_PARDISO__

// single precision. Much faster and more memory efficient
// it is accurate enough even for convergence study
//#define SINGLE_PRECISION

const long maxNumThreads = omp_get_max_threads();

const long dim_node    = 3;
const long dim_node_1D = 2;
//static const long seg = 100; //600;// self-impedance element, divide into smaller segments

// number of Gaussian quadrature points
// choose from 1, 3, 4, 6, 7, 13, 16, 25, 33, and 42.
static const long npqa = 4;//3;
static const long npqb = 4;//4;// This is for least square
static const long npqc = 1;    // This is for (inverse) Fourier transform
static const long npla = 4;//4; // 1-D quadrature
static const long nplb = 4;//4; // 1-D quadrature


static const long max_tet_mat_dim   = 105;
static const long max_tri_mat_dim   = 30;
static const long max_edge_rot_dim  = 1;
static const long max_edge_grad_dim = 4;
static const long max_face_rot_dim  = 9;
static const long max_face_grad_dim = 6;
static const long max_volu_rot_dim  = 11;
static const long max_volu_grad_dim = 4;

// Patran's tetra10 is different from Cubit's tetra10;  Their tetra4 are exactly the same.
// patran to cubit
const static long p2c[10] = { 0, 2, 4, 9, 1, 3, 5, 6, 7, 8 };// local vertices, for tetra10

// tet10
const static long l2v[4] = { 0, 2, 4, 9 };// local vertices, for tetra10
const static long l2m[6] = { 1, 5, 6, 3, 7, 8 };// local mid_vertices, for tetra10
const static long e2v[6][2] = { { 0, 1 }, { 0, 2 }, { 0, 3 }, { 1, 2 }, { 1, 3 }, { 2, 3 } };//edge->vertices
const static long f2v[4][3] = { { 0, 1, 2 }, { 0, 1, 3 }, { 0, 2, 3 }, { 1, 2, 3 } };//face-vertices
const static long f2e[4][3] = { { 0, 1, 3 }, { 0, 2, 4 }, { 1, 2, 5 }, { 3, 4, 5 } };//face->edges

// tri6
const static long t_l2v[3] = { 0, 2, 4 };// local vertices, for tri6
const static long t_l2m[3] = { 1, 3, 5 };// local mid_vertices, for tri6
const static long t_e2v[3][2] = { { 0, 1 }, { 1, 2 }, { 0, 2 } };//edge->vertices
const static long t_e2nv[3] = { 2, 0, 1 };//edge->not vertices

const static double c_zero = 2.99792458e8;
const static double c0     = 2.99792458e8;
const static double eta0   = 376.7303134617707;
const static double gamma_const  = std::exp(0.57721566490153286060651209008240243104215933593992);
const static std::complex<double> ZJ(0.0, 1.0);
const static std::complex<double> ZZERO(0.0, 0.0);
const static std::complex<double> ZONE(1.0, 0.0);

static const double mu0  = 4e-7*M_PI;
static const double eps0 = 1.0/c_zero/c_zero/mu0; //8.85e-12;

#include "quadrature.h"

#endif
