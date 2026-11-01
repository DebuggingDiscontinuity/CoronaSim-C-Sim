#ifndef __MASK__
#define __MASK__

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
#include "pupil.h"
#include "newton.h"
#include "caches.h"
#include "kdirproblem.h"

#include <Problem.h>
#include <Algorithm.h>
#include <Solution.h>
#include <Operator.h>
#include <GDE3.h>
#include <DifferentialEvolutionCrossover.h>
#include <DifferentialEvolutionSelection.h>
#include <ProblemFactory.h>
#include <iostream>
#include <time.h>
#include <memory.h>



#include "alglibinternal.h"
#include "alglibmisc.h"
#include "linalg.h"
#include "solvers.h"
#include "optimization.h"
#include "diffequations.h"
#include "specialfunctions.h"
#include "integration.h"
#include "statistics.h"
#include "interpolation.h"
#include "fasttransforms.h"
#include "dataanalysis.h"

using namespace alglib;

class mask
{

public:

// static long         s_dof_tot_mask;
// static long         s_dof_tot_lyot;
// static alglib::real_2d_array s_A_real_matrix,s_A_imag_matrix;
// static alglib::real_1d_array s_b_real_matrix, s_b_imag_matrix;



  params                *param;

  long                   mask_dim;
  long                   mask_seg;
  long                   mask_charge_num;
  int                    ampl_hold;
  int                    force_phase;
  double                 mask_seg_len;
  std::string            mask_file;
  std::vector<long>      mask_region;
  long                   basis_order;
  double                 K0, K1;
  double                 dim_tran;
  int                    complex_opt;

  // 0: No mask;
  // 1: flat-top mask;
  // 2: least-square optimized mask;
  // 3: Read mask result from file.
  int                    mask_opt;

  long                   ls_method;
  long                   ls_rcond;

  std::string            maskDirName;

  std::vector<node>      nodes_mask;
  std::vector<face>      faces_mask;
  std::vector<long>      domainId_mask;

  long                   dof_tot_mask;
  std::vector<dof_node>  dof_nodes_mask;

  long                   num_mask;
  std::vector<long>      mask_faces;

  long                   dof_tot_lyot;

  long                   nRows;
  long                   matSize_mask;
  std::complex<double>  *mat_mask;
  std::complex<double>   *rhs_mask;
  std::complex<double>   *sln_mask;
  std::complex<double>  *mat_mask_c;
  std::complex<double>  *rhs_mask_c;
  std::complex<double>  *sln_mask_c;

  long                   num_mask_eval;
  long                   dof_tot_mask_eval;
  std::vector<dof_node>  dof_nodes_mask_eval;
  std::complex<double>  *sln_mask_eval;

  double                *mat_mask_1Dk;
  double                *rhs_mask_1Dk;
  double                *sln_mask_1Dk;

std::complex<double>                *mat_mask_1Dk_c;
std::complex<double>                *rhs_mask_1Dk_c;
std::complex<double>                *sln_mask_1Dk_c;

  std::complex<double>  *mat_mask_1Dphi;
  std::complex<double>  *rhs_mask_1Dphi;
  std::complex<double>  *sln_mask_1Dphi;
  std::complex<double>  *vortex_sln_mask_1Dphi;
  std::complex<double>  *vortex_sln_mask_dis_1Dphi;
  std::complex<double>  *sln_mask_bow_1Dphi;

  alglib::real_2d_array A_real_matrix,A_imag_matrix;
  alglib::real_1d_array b_real_matrix, x_real_matrix, b_imag_matrix, x_imag_matrix,x_total_matrix;

  long                   ld_mask;

  long                  eigIdx, num_eig;

  double               *eig_Vec;

  // Pupil
  node                 *nodes_pupil;
  face                 *faces_pupil;

  int                   pupil_spectral;
  long                  num_pupil;
  long                 *pupil_faces;

  long                  dof_tot_pupil;
  dof_node             *dof_nodes_pupil;

  //std::string           pupilDirName;

  // Lyot

  //node                 *nodes_lyot;
  //face                 *faces_lyot;

  //long                  num_nodes_lyot;
  //long                  num_faces_lyot;
  //long                  num_lyot;
  //long                 *lyot_faces;

  //long                  dof_tot_lyot;
  //dof_node             *dof_nodes_lyot;

  //std::complex<double> *sln_lyot;


  lapack_solver ls;
  GaussNewton   gn;

  VtkIO         vtkOut;

  tri_rule<npqa> pqa;
  tri_rule<npqb> pqb;
  tri_rule<npqc> pqc;
  seg_rule<nplb> plb;


public:

  void Initialize(params * ps);
  void Number_DoFs(long num_eig_calc);
  void Initialize_Pupil(long num_eig_calc, node *nodes_pl, face *faces_pl, long num_pl, long *pl_faces,
                        long dof_tot_pl, long dof_tot_ly, dof_node *dof_nodes_pl, double *eigV);
  //void Initialize_Lyot(long num_node_lt, node *nodes_lt, long num_face_lt, face *faces_lt, long num_lt, long *lt_faces,
  //                     long dof_tot_lt, dof_node *dof_nodes_lt, std::complex<double> *lyotV);

  void Allocate_Memory();
  void Matrix_Assembly_1D_k(long eIdxIpt);
  void Matrix_Assembly_1D_phi(long eIdxIpt);
  void Matrix_Assembly_2D();

  void Mask_LS_Solve(std::string pupilDirName, long eIdxIpt);
  void Mask_GN_Solve();

  void Write_1D_k_all(std::string pupilDirName, long idxCnt, long * rank, double * resd);
  void Write_1D_k(std::string pupilDirName, long rcond, long rank, double resd);
  void Write_1D_k_complex(std::string pupilDirName, long rcond, long rank, double resd);
  void Write_1D_k_mat_vec(std::string pupilDirName, long row, long col, double *mat, double *vec);
  void Read_1D_k(std::string pupilDirName, long rcond);

  void Write_1D_phi(std::string pupilDirName, long rcond, long rank, double resd);
  void Write_1D_phi_all(std::string pupilDirName, long idxCnt, long * rank, double * resd);
  void Write_1D_phi_charge(std::string pupilDirName, long charge_repeat, std::vector<std::vector<std::complex<double> > > &sln_array, double * resd);
  void Write_1D_phi_charge(std::string pupilDirName, long charge_repeat, std::vector<std::vector<double> > &sln_array_amp, std::vector<std::vector<double> > &sln_array_pha, double * resd);

  void VTK_export(long plIdx);
  void Scatter_Output(long triNum, long nodNum, std::vector<double> &eig_Val);
  void Assemble_Solve_Output_1D_k(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val);
  void function_cx_1_func(const complex_2d_array &A_matrix, const complex_2d_array &x_matrix,  complex_2d_array &func, const ae_int_t m, const ae_int_t n, const ae_int_t k,void *ptr);
  //void nlcfunc2_jac_test(const real_1d_array &x, real_1d_array &fi, real_2d_array &jac, void *ptr);
  void Assemble_Solve_Output_Complex_1D_k(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val);
  void Assemble_Solve_Output_1D_phi(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val);
  void Assemble_Solve_Output_alglib_1D_phi(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val);

  void Calculate_Throughput_1D_k(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val);
  void Optimize_Throughput_1D_k(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val);
  void Pupil_to_Mask(std::string pupilDirName, std::vector<double> &eig_Val);

  void Finalize();

};

#endif
