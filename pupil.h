#ifndef __PUPIL__
#define __PUPIL__

#include <sys/stat.h>
//#include <thread>         // std::this_thread::sleep_for
//#include <chrono>         // std::chrono::seconds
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
#include "mask.h"



class pupil
{
public:

  params                *param;

  std::string            pupil_file;
  //std::vector<long>      pupil_region;
  //std::vector<long>      lyot_region;
  int                    eigen_solver;

  long                   basis_order;
  double                 K0, K1;
  double                 dim_tran;

  double                 Spatial_Area;
  double                 Spectral_Area;
  double                 N_2D;

  std::string            pupilDirName;

  std::vector<node>      nodes_pupil;
  std::vector<face>      faces_pupil;
  std::vector<long>      domainId_pupil;

  std::vector<long>      perturbed_panel;

  int                    pupil_spectral;
  long                   dof_tot_pupil;
  std::vector<dof_node>  dof_nodes_pupil;

  long                   num_pupil;
  std::vector<long>      pupil_faces;

  long                   matSize_pupil;
  double                *mat_A, *mat_B;
  double               **mat_Bi;
  double                *lambda;
  double               **eig_X;

  std::vector<double>    eig_Val;
  std::vector<double>    eig_Vec;

  long                   num_eig;

  node                  *nodes_mask;
  face                  *faces_mask;

  long                   num_mask;
  long                   dof_tot_mask;
  double                 mask_seg_len;
  double                *sln_mask_1Dk;
  long                   ld_mask;

  long                   dof_tot_lyot;

  lapack_solver s;

  VtkIO         vtkOut;

  tri_rule<npqa> pqa;
  tri_rule<npqb> pqb;
  seg_rule<npla> pla;
  seg_rule<nplb> plb;


private:

  // IFEAST Related Variables
  MKL_Complex16         FEAST_Ze;
  double               *FEAST_work1;
  MKL_Complex16        *FEAST_work2;
  double               *FEAST_Aq, *FEAST_Bq;

  int                   FEAST_fpm[128];
  double                FEAST_epsout;
  int                   FEAST_loop;
  double                FEAST_Emin, FEAST_Emax;
  int                   FEAST_M0;
  int                   FEAST_M;
  double               *FEAST_res;
  int                   FEAST_info;


public:

  void Initialize(params * ps);
  void Number_DoFs(long num_eig_calc);
  void Matrix_Assembly();
  void Update_Mask(long n_mask, long dof_mask, double mask_len, double *mask_func, long leading_dim_mask);
  void Update_Assembly(long mask_idx);
  void Pupil_Solve();
  void Sensitivity();
  void Write_Perturb_Mat(long zIdx, long zTot, std::complex<double> ** pMat);
  void Write_Sensity_Mat(double ** pMat);
  void Write_Local_Orthogonal_Vec(double ** DMat, int cIdx);
  void VTK_export(long iterCnt);
  void Scatter_Output();
  void Calculate_Throughput(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val);
  void Calculate_Throughput_1DK(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val, long num_mask_ipt);
  void Finalize();

};

#endif
