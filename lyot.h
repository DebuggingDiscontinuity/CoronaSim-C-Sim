#ifndef __LYOT__
#define __LYOT__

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
#include "mask.h"

class lyot
{

public:

  params                *param;

  double                 lyot_size;
  std::string            lyot_file;
  std::vector<long>      lyot_region;
  long                   basis_order;
  double                 K0, K1;
  double                 dim_tran;

  std::string            lyotDirName;

  std::vector<node>      nodes_lyot;
  std::vector<face>      faces_lyot;
  std::vector<long>      domainId_lyot;

  long                   dof_tot_lyot;
  std::vector<dof_node>  dof_nodes_lyot;

  long                   num_lyot;
  std::vector<long>      lyot_faces;


  std::complex<double>  *sln_lyot;
  std::complex<double>  *fieldVal;

  long                  eigIdx, num_eig;

  double               *eig_Vec;
  std::complex<double> *image_Vec;

  // Pupil

  node                 *nodes_pupil;
  face                 *faces_pupil;

  long                  num_nodes_pupil;
  long                  num_faces_pupil;
  long                  num_pupil;
  long                 *pupil_faces;

  long                  dof_tot_pupil;
  dof_node             *dof_nodes_pupil;

  //std::string           pupilDirName;

  // Mask

  // 0: No mask;
  // 1: flat-top mask;
  // 2: least-square optimized mask;
  // 3: Read mask result from file.
  int                   mask_opt;

  node                 *nodes_image;
  face                 *faces_image;

  long                  num_nodes_image;
  long                  num_faces_image;
  long                  num_image;
  long                 *image_faces;

  long                  dof_tot_image;
  dof_node             *dof_nodes_image;

  std::complex<double> *sln_mask;
  double                mask_seg_len;
  long                  num_mask;
  long                  dof_tot_mask;


  VtkIO          vtkOut;

  tri_rule<npqa> pqa;
  tri_rule<npqb> pqb;
  tri_rule<npqc> pqc;
  seg_rule<nplb> plb;


public:

  void Initialize(params * ps);
  void Number_DoFs();
  void Initialize_Pupil(long num_nodes_pl, node *nodes_pl, long num_faces_pl, face *faces_pl, long num_pl, long *pl_faces,
                        long dof_tot_pl, dof_node *dof_nodes_pl, double *eigV);
  void Initialize_Mask(long num_eig_calc, int mask_dim,
                       long num_node_im, node *nodes_im, long num_face_im, face *faces_im,
                       long num_im, long *im_faces, long dof_tot_im,
                       dof_node *dof_nodes_im, std::complex<double> *imageV,
                       long maskNum, long dof_tot_mk, std::complex<double> * maskV, double maskSegLen);

  //void Pupil_to_Lyot(std::string pupilDirName, std::vector<double> &eig_Val);
  void Mask_to_Lyot(std::string pupilDirName, std::vector<double> &eig_Val);
  void Mask_to_Lyot_2D(std::string pupilDirName, std::vector<double> &eig_Val);

  void Finalize();

};

#endif
