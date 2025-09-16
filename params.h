#ifndef __PARAMS__
#define __PARAMS__

// this is used to configure the parameters
// all the controling parameters are here

// the format is setting as follows
//  comment line startes with "#" or "*"

#include <iostream>
#include <complex>
#include <string>
#include <vector>
#include <map>
#include "array.h"

struct material {
  long domain_id; // we should make it a string in the future
  long isotropic;
  long lossy; // 0: lossless; 1: lossy
  std::complex<double> eps_r;
  std::complex<double> mu_r;
  double sigma;
  //std::complex<double> eps_r_tensor[3];
  //std::complex<double> mu_r_tensor[3];

  void print_info()
  {
    //std::cout << "material info...\n" << std::endl;
    std::cout << std::endl;
    std::cout << "domain " << domain_id << ": " << (lossy?"lossy":"lossless") << std::endl;
    std::cout << "   mu_r = " << mu_r << "\t";
    std::cout << "  eps_r = " << eps_r << "\t";
    std::cout << "  sigma = " << sigma << std::endl;
  }
};


class params
{
private:
  std::multimap<std::string,std::string> paraMap;

public:

  params();

  ~params();

  void disp(void) const;
  void readParameters(const std::string & fileName);

  std::string version;

  bool vtk_out;
  bool scatter_out;

  int task_opt;

  int pupil_opt;
  double pupil_radius;

  // Mask problem:
  // 0: 1.5-D in k
  // 1: 1.5-D in phi
  // 2: 2-D
  long mask_dim;
  long mask_seg;
  long mask_charge;
  int  ampl_hold;
  int  force_phase;
  // 0: No mask;
  // 1: flat-top mask;
  // 2: least-square optimized mask;
  // 3: Read mask result from file.
  int  mask_opt;
  int  complex_opt;
  int  mask_point_match;
  int  mask_opt_bounded;

  // A = pi*(D/2)^2      = pi*r^2 : Spatial area
  // K = pi*[2*pi*N/D]^2 = pi*k^2 : Spectral area
  // N = sqrt(A*K)/pi^2           : Electrical size of the aperture.
  // r: radius of the aperture.
  // k: wavenumber, radius in the spectral domain

  // lambda = D/N : wavelength
  // k = 2*pi / lambda

  // N2D = K * A / (2*pi)^2 = k^2*A/(4*pi) = k^2 * r^2 / 4

  //bool   N_k; // true: N2D specified; false: k specified
  double lambda;
  double K0, K1;
  double N, K_Area, Area;
  double N2D;
  long    basis_order;
  double dim_tran;
  std::vector<long> pupil_region;
  std::vector<long> lyot_region;
  long    numbr_eigenvalues;
  long    extra_eigenvalues;
  int     eigen_solver;
  //std::vector<double> freqs;
  //std::vector<double> dim_tran;

  // == Lyot ==
  double lyot_size;

  double lowest_cube_size;

  std::string pupil_file, mask_file, lyot_file, camera_file;

  int    pupil_spectral;

  int    sensitivity_analysis;
  std::vector<long> perturbed_panel;

  long   least_square;
  long   ls_rcond;

  bool   throughput;

  //long field_format;

  //nym::Vector<double,3> current_direction;

  //std::vector<std::string> material_tags;
  //std::vector<material> materials;
};




class OptimizationParameter
{
private:
  std::multimap<std::string,std::string> paraMap;


public:

  // Convergence criterion
  double misFitAbs;   // Absolute error of the mis-fit to the measurement
  double misFitRel;   // Relative error of the mis-fit to the measurement
  double cParamRel;   // Relative error of the control parameters
  // double costFunRel;  // Relative error of the cost function

  // Divergence criterion
  int iterMin, iterMax;  // Min and Max Iteration Counts

  // Broyden method
  // int BroydenSwitch;

  // Optimization related parameters
  int    expectedValue;
  int    rhoMiniSwitch;
  int    normalization;
  int    vecNormSwitch;

  // Weighting matrix
  int    weightMatSwitch;

  // Iterative refinement for the LDLT solver
  int    iterRefineCnt;

  // Nonlinear transformation
  int    nlTransSwitch;

  // Line search
  int    lsType;
  int    lsBTCntMax;
  int    lsL2SlpMdp;
  int    lsL2CntMax;
  double lsNuMin;
  int    lsAdapt;
  //double lsNuMax;  // NOT NECESSARY

  // Penalty related
  int    regularization;
  int    dampingSwitch;
  double lambdaBase, lambda;

  double singularSmoothRati;
  double penaltyCoef;
  double penaltyUpperBound, penaltyLowerBound;
  double smoothingRatio;

  // Deltas for finite differencing: phidel, dipdel, sgmdel, ridel, budydel
  // Penalty related coefficients: coef_entropy_term, coef_continual_term, coef_L2norm_term

  //double LagMultMin, LagMultMax;  // Limit values for the Lagrange multiplier
  //double LagMult;                 // Lagrange multiplier

public:

  void readParameters(const std::string & fileName);
};




#endif
