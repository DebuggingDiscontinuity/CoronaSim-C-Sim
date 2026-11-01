#pragma once
#include <memory>
#include <vector>
#include <array>
#include "array.h"
#include "tinymat.h"
#include "env_vars.h"
#include "mesh.h"
#include "solver.h"
#include "solver_krylov.h"
#include "solver_lapack.h"
#include "subs.h"
//#include "quadrature.h"
#include "basis.h"
#include "simplex.h"
#include "dof.h"
//#include "umfpack.h"
#include "VTKIO.h"
#include "params.h"
#include "green.h"
#include "pupil.h"

struct LyotCache {
  // We store only Lyot triangles (compressed list)
  std::vector<long> lyotTriIdx;               // indices into faces_pupil[]
  std::vector<std::array<double,3>> rLyt;     // triangle center coords
  std::vector<double> wtLyt;                  // center-point weight
  std::vector<double> projLyt;                // rLyt·u  (u = [cos(phi_i), sin(phi_i)])
  std::vector<double> rMag;                   // |rLyt|  useful for circular kernel

  inline long size() const { return (long)lyotTriIdx.size(); }
};


LyotCache buildLyotCache(
    long triNum,
    const std::vector<face>& faces_pupil,
    const std::vector<node>& nodes_pupil,
    double phi_i);

struct MaskQuadCache {
  int num_mask = 0;
  int nplb = 4; // quadrature points per segment

  // m = maskColIdx*nplb + jj
  std::vector<double> k;                     // rMsk at quad sample
  std::vector<double> wt;                    // wtMsk
  std::vector<std::array<double,2>> jMfun;   // basis at quad point
  std::vector<std::array<long,2>> coldofs;   // global DOF indices: {maskColIdx, maskColIdx+1}

  // Optional circular-pupil speedup:
  // precompute Ak[m] = R * J1(R*k[m]) once per run (R known)
  std::vector<double> Ak; // same length as k

  inline long index(long maskColIdx, int jj) const { return maskColIdx*nplb + jj; }
  inline long size() const { return (long)k.size(); }
};


MaskQuadCache buildMaskQuadCache(
    int num_mask,
    int nplb,
    double mask_seg_len,
    const nym::Matrix<double>& plb,
    double pupil_radius,
    bool precomputeAk);

struct PupilCache {
  long num_pupil = 0;
  int npqb = 4;

  // q = pIdx*npqb + kk
  std::vector<std::array<double,3>> rPil;     // x,y,z
  std::vector<double>               wtPil;
  std::vector<std::array<double,3>> jPfun;    // dim_node=3
  std::vector<std::array<long,3>>   pildofs;

  inline long index(long pIdx, int kk) const { return pIdx*npqb + kk; }
  inline long size() const { return num_pupil*npqb; }
};

enum class TaskMode {
  MaskOnly = 1,
  PupilOnly = 0,
  PupilThenMask = 2
};

struct ThroughputContainer {
  // Sizes
  int dof_tot_mask = 0;   // global mask DOFs (>= num_mask+1 for linear FEM)
  int num_mask = 0;
  int nplb = 4;

  long triNum = 0;        // total triangles in faces_pupil (Lyot mesh container)
  long num_pupil = 0;     // number of pupil faces used for general pupil integration
  int  npqb = 4;

  // Physical params
  double pupil_radius = 0.0;  // R
  double D = 0.0;             // diameter
  double phi_i = 0.0;         // usually 0 in your runs

  // Mode flags
  bool circularPupil = true;
  TaskMode taskMode = TaskMode::MaskOnly;

  // Objective sample points
  std::vector<double> alphas; // 5 alphas (alpha' in your code)

  // Caches (shared, read-only)
  std::shared_ptr<const MaskQuadCache> maskCache;
  std::shared_ptr<const LyotCache>     lyotCache;
  std::shared_ptr<const PupilCache>    pupilCache; // only used in general pupil path

  // If you need eig_Vec in general pupil path
  const double* eig_Vec = nullptr; // or std::complex<double>* if applicable
  long num_eig = 0;
  long eigIdx = 0; // fixed per evaluation if you keep it that way
};