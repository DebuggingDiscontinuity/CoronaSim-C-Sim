#ifndef __CAMERA__
#define __CAMERA__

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
#include "lyot.h"

class camera
{

public:

  params                *param;

  std::string            camera_file;
  std::vector<long>      camera_region;
  long                   basis_order;
  double                 K0, K1;
  double                 dim_tran;

  std::string            cameraDirName;

  std::vector<node>      nodes_camera;
  std::vector<face>      faces_camera;
  std::vector<long>      domainId_camera;

  long                   dof_tot_camera;
  std::vector<dof_node>  dof_nodes_camera;

  long                   num_camera;
  std::vector<long>      camera_faces;


  //std::complex<double>  *sln_camera;


  long                  eigIdx, num_eig;

  std::complex<double> *eig_Vec;

  double                lyot_size;
  node                 *nodes_lyot;
  face                 *faces_lyot;

  long                  num_nodes_lyot;
  long                  num_faces_lyot;
  long                  num_lyot;
  long                 *lyot_faces;

  long                  dof_tot_lyot;
  dof_node             *dof_nodes_lyot;


  VtkIO          vtkOut;

  tri_rule<npqa> pqa;
  tri_rule<npqb> pqb;
  tri_rule<npqc> pqc;
  //seg_rule<npla> pla;


public:

  void Initialize(params * ps);
  void Number_DoFs();

  void Initialize_Lyot(long num_eig_calc, long num_node_lt, node *nodes_lt, long num_face_lt, face *faces_lt, long num_lt, long *lt_faces,
                       long dof_tot_lt, dof_node *dof_nodes_lt, std::complex<double> *eigV);

  void Lyot_to_Camera(std::string pupilDirName, std::vector<double> &eig_Val);

  void Finalize();

};

#endif
