#include <memory.h>
#include <algorithm>
#include <fstream>
#include <string>
#include <iomanip>
#include <sstream>
#include <cstdlib>
#include "params.h"
#include "env_vars.h"

template <class T>
void stringTo(T& t, const std::string& s)
{
  std::istringstream iss(s);
  iss >> t;
}

template<typename T>
std::string toString(const T& x)
{
  std::ostringstream oss;
  oss << x;
  return oss.str();
}

void writeSettingToDisk(const std::string &path, const long my_id) //const
{
}

// the file format
std::string charToString(const char * ch)
{
  std::string s;
  long flag_equal = 0;
  while(*ch!='*' && *ch!='\0' && *ch!='\r') { // '\r' is suggested by TJ-Lu, in linux, we need this, in Win, we don't
    if (*ch=='/' && *(ch+1)=='/') break; // comment
    if (*ch=='=') flag_equal = 1;

    if (flag_equal!=2) {
      if (*ch==' ' || *ch==';' || *ch=='"') ++ch;
      else s.push_back(*ch++);
    } else {
      if (*ch==';' || *ch=='"') ++ch;
      else s.push_back(*ch++);
    }

    if (flag_equal==1 && *ch!=' ') flag_equal = 2;
  }

  return s;
}

void sperateKeyVal(const std::string & src, std::string & key, std::string & val)
{
  bool beforeEqual = true;
  for (long i=0; i<src.size(); ++i) {
    const char elem = src[i];
    if (elem=='=') {
      beforeEqual = false;
    }
    else {
      if (beforeEqual) key.push_back(elem);
      else val.push_back(elem);
    }
  }
}

// this is extremely general
template <class _ty1, class _ty2>
void readset(_ty1 &src, std::string key, _ty2 &val)
{
  typename _ty1::iterator itMap = src.find(key);
  if (itMap!=src.end()) {
    std::string s = itMap->second;
    stringTo(val,s);
  }
  else {
    std::cerr << "error: no " << key << std::endl;
    std::exit(1);
  }
}

// dynamic size
template <class _ty1, class _ty2>
void readsets_dynamic(_ty1 &src, std::string key, _ty2 &val)
{
  typename _ty1::iterator itMap = src.find(key);
  if (itMap!=src.end()) {
    std::string s = itMap->second;
    std::string s2;
    long ix = s.find(' ');
    if (ix!=std::string::npos) {
      s2.assign(s.begin(),s.begin()+s.find(' '));
      typename _ty2::value_type value;
      stringTo(value,s2);
      val.push_back(value);

      while( s.size() != s2.size() ) {
        s.assign(s.begin()+s.find(' '),s.end());
        if (s.find_first_not_of(' ')!=std::string::npos) {
          s.assign(s.begin()+s.find_first_not_of(' '),s.end());
          long ix = s.find(' ');
          if (ix!=std::string::npos) s2.assign(s.begin(),s.begin()+s.find(' '));
          else s2 = s;
          stringTo(value,s2);
          val.push_back(value);
        }
        else break;
      }
    }
    else {
      s2 = s;
      typename _ty2::value_type value;
      stringTo(value,s2);
      val.push_back(value);
    }
  }
  else {
    std::cerr << "error: no " << key << std::endl;
    std::exit(1);
  }
}

// static, size has to be telled first
template <class _ty1, class _ty2>
void readsets(_ty1 &src, std::string key, _ty2 &val, long num)
{
  if (num == 0) return;
  typename _ty1::iterator itMap = src.find(key);
  val.resize(num);
  if (itMap!=src.end()) {
    std::string s = itMap->second;
    std::string s2(s.begin(),s.begin()+s.find(' '));
    stringTo(val[0],s2);

    for (long i=1; i<num; ++i) {
      s.assign(s.begin()+s.find(' '),s.end());
      s.assign(s.begin()+s.find_first_not_of(' '),s.end());
      long ix = s.find(' ');
      if (ix!=std::string::npos) s2.assign(s.begin(),s.begin()+s.find(' '));
      else s2 = s;
      stringTo(val[i],s2);
    }
  }
  else {
    std::cerr << "error: no " << key << std::endl;
    std::exit(1);
  }
}

template<class _ty1, class _ty2>
void refill(_ty1 &src, std::string key, _ty2 &val)
{
  _ty2 core;
  readsets(src,key,core,3);
  float x1 = core[0];
  float x2 = core[1];
  long n = core[2];

  val.reserve(n);
  float dx = 0;
  if (n>1) dx = (x2-x1)/(core[2]-1);
  for (long i=0; i<n; ++i) val.push_back(x1+dx*i);
  val[n-1] = x2;
}

void assertVal(std::string entryNameIpt, bool valid)
{
  if (!valid)
  {
    std::cout << "\n\t" << "Illegal parameter input: " << entryNameIpt << std::endl;
    exit(1);
  }
}

// ========================================================================
// ========================================================================
params::params()
{
  version = "1.0.0.0";
}

params::~params()
{
  //std::cout << "deconstruct params" << std::endl;
}

void params::readParameters(const std::string & fileName)
{
  std::ifstream ifs(fileName.c_str(), std::ios::in);

  if (! ifs.is_open()) {
    std::cout << "error opening " << fileName << std::endl;
    std::exit (1);
  }
  const long bufSize = 256;
  char buf[bufSize];
  std::string s;
  while (ifs) {
    memset(buf,'\0',bufSize);
    ifs.getline(buf,bufSize,'\n');
    if (*buf=='*') continue;  // comment line
    s = charToString(buf);
    if (s.size()==0) continue;  // blank line
    std::string key, val;
    sperateKeyVal(s, key, val);
    paraMap.insert(std::pair<std::string,std::string>(key,val));
  }
  ifs.close();


  //std::vector<double> N2D_tmp, K_tmp;
  //readsets_dynamic(paraMap,"N2D",N2D_tmp);
  //readsets_dynamic(paraMap,"K",  K_tmp);
  //if (N2D_tmp.size() + K_tmp.size() != 1)
  //{
  //  std::cout << "ERROR: Must specify either N2D or K, not both!!" << std::endl;
  //  exit(1);
  //}
  //if (N2D_tmp.size() == 1) { N2D = N2D_tmp[0]; K = 0.0;      N_K = true;  }
  //if (K_tmp.size()   == 1) { N2D = 0.0;        K = K_tmp[0]; N_K = false; }

  readset(paraMap, "wavelength", lambda);


  // ===============================================================================
  // Common Param

  readset(paraMap, "basis_order", basis_order);
  readset(paraMap, "dim_tran",    dim_tran);
  readset(paraMap, "vtk_out",     vtk_out);
  readset(paraMap, "scatter_out", scatter_out);
  readset(paraMap, "mask_dim", mask_dim);

  //  ========   Mesh Files   =======================================
  readset(paraMap, "pupil_file",     pupil_file);
  if (mask_dim == 2 || pupil_spectral == 1) readset(paraMap, "mask_file", mask_file);
  readset(paraMap, "lyot_file", lyot_file);
  readset(paraMap, "camera_file", camera_file);

  // ========   Task Type   ========================================
  readset(paraMap, "task_opt",    task_opt);
  readset(paraMap, "complex_opt",  complex_opt);

  // Pupil Option:
  readset(paraMap, "pupil_opt",   pupil_opt);
  readset(paraMap, "pupil_radius",pupil_radius);

  // ========   Dimensions   =======================================
  readset(paraMap, "wavelength", lambda);
  //readset(paraMap, "mask_radius",  K0);
  K0 = 2.0*M_PI/lambda;

  if (mask_dim != 2)                        readset(paraMap, "mask_seg",  mask_seg);
  if (mask_dim == 1) {
    readset(paraMap, "mask_charge_num",  mask_charge);
    readset(paraMap, "ampl_hold",  ampl_hold);
  
    if (mask_charge > 0) {
      long temp = long(mask_seg/mask_charge);
      if (temp*mask_charge < mask_seg) {
        ++temp;
        mask_seg = temp*mask_charge;
      }
      readset(paraMap, "force_phase",  force_phase);
    }
    else {
      mask_charge = 0;
      //mask_seg    = 840; // least common multiple of 1 to 8
      mask_seg    = 480; // least common multiple of 1 to 6
    }
  }

  // ========   Solver Options   ===================================
  readset(paraMap,"number_eigenvalues", numbr_eigenvalues);
  readset(paraMap, "sensitivity_analysis",     sensitivity_analysis);
  readsets_dynamic(paraMap, "perturbed_panel", perturbed_panel);
  for (long i=0; i<perturbed_panel.size(); ++i) --perturbed_panel[i]; // index starts from 0 in the code.
  // 0: No mask;
  // 1: flat-top mask;
  // 2: least-square optimized mask;
  // 3: Read mask result from file.
  readset(paraMap, "mask_opt", mask_opt);
  readset(paraMap, "mask_point_match", mask_point_match);
  readset(paraMap, "mask_opt_bounded", mask_opt_bounded);

  readset(paraMap,"ls_rcond",ls_rcond);
  readset(paraMap, "pupil_spectral", pupil_spectral);

  // ========   Throughput Calculation   ===========================
  readset(paraMap, "throughput",  throughput);

  // ===============================================================
  // ========   Everything Beyond This Point Is   =============== ||
  // ================   Set As Default Value   ================== ||
  // ===============================================================

  //readsets_dynamic(paraMap, "pupil_region", pupil_region);

  // 0: MKL
  // 1: IFEAST
  readset(paraMap,"eigen_solver", eigen_solver);

  readset(paraMap,"least_square",least_square);


  // ===============================================================
  // ========   Everything Beyond This Point Is   =============== ||
  // ====================   Not Used   ========================== ||
  // ===============================================================

  readset(paraMap, "image_radius", K1);
  readset(paraMap, "lyot_size", lyot_size);
  readset(paraMap, "basis_order", basis_order);
  readset(paraMap,"extra_eigenvalues",  extra_eigenvalues);

  //readsets_dynamic(paraMap, "lyot_region",  lyot_region);

  //readset(paraMap,"field_format",field_format);

  //readset(paraMap,"lowest_cube_size",lowest_cube_size);
  lowest_cube_size = 1E6;

  // ======================================================================

  /*
  readsets_dynamic(paraMap,"material_tags",material_tags);
  material mt0; materials.push_back(mt0);
  for (long i=0; i<material_tags.size(); ++i) {
    std::vector<double> eps_mu;
    readsets_dynamic(paraMap,material_tags[i],eps_mu);
    if (eps_mu.size() != 6) {
      std::cout << "ERROR: eps_mu.size() != 6" << std::endl;
      exit(1);
    }

    material mt;
    stringTo(mt.domain_id,material_tags[i]);
    mt.isotropic = 1;
    mt.mu_r  = std::complex<double>(eps_mu[0],eps_mu[1]);
    mt.eps_r = std::complex<double>(eps_mu[2],eps_mu[3]);
    mt.sigma = eps_mu[4];
    mt.lossy = long(eps_mu[5]+1e-16);

    materials.push_back(mt);
  }
  */
}

void params::disp(void) const
{
  //system("clear");
  std::cout << "\n==========================================================\n" << std::endl;
  std::cout << "Coronagraph Pupil-Mask-Lyot Co-Design" << std::endl;
  //std::cout << "Version: "<< version << std::endl << std::endl;
  std::cout << "Dr. Su Yan @ Howard University, 2020 " << std::endl << std::endl;
  std::cout << "  task_opt        = " << task_opt << std::endl;
  std::cout << "  mask_dim        = " << mask_dim << std::endl;
  std::cout << "  mask_opt        = " << mask_opt << std::endl;
  std::cout << "  mask_bounded    = " << mask_opt_bounded << std::endl;
  std::cout << "  mask_radius     = " << K0 << std::endl;
  if (mask_point_match == 0) std::cout << "  mask_testing    = Galerkin Test" << std::endl;
  else                       std::cout << "  mask_testing    = Point Matching" << std::endl;
  //std::cout << "  image_radius    = " << K1 << std::endl;
  //std::cout << "   lyot_size      = " << lyot_size << std::endl;
  std::cout << "  basis_order     = " << basis_order << std::endl;
  std::cout << "  num_eigenval    = " << numbr_eigenvalues << std::endl;
  std::cout << "  dim_tran        = " << dim_tran << std::endl;
  //std::cout << "  pupil_region    = ";
  //for (long i=0; i<pupil_region.size(); ++i) std::cout << pupil_region[i] << "  "; std::cout << std::endl;
  //std::cout << "  lyot_region     = ";
  //for (long i=0; i<lyot_region.size(); ++i) std::cout << lyot_region[i] << "  "; std::cout << std::endl;
  std::cout << "  perturbed_panel = ";
  for (long i=0; i<perturbed_panel.size(); ++i) std::cout << perturbed_panel[i]+1 << "  ";
  std::cout << std::endl << std::endl;

  if (throughput==1) std::cout << "  Calculate throughput." << std::endl;

  std::cout << "==========================================================\n" << std::endl;
}



// ========================================================================
// ========================================================================

void OptimizationParameter::readParameters(const std::string & fileName)
{
  // Initialization
  misFitAbs = 0.0;
  misFitRel = 0.0;
  cParamRel = 0.0;

  //vector<vector<double> > wightMat;
  iterMin = 0;
  iterMax = 0;

  // BroydenSwitch = 0;

  rhoMiniSwitch = 0;
  normalization = 0;
  vecNormSwitch = 0;

  weightMatSwitch = 0;

  iterRefineCnt = 0;

  nlTransSwitch = 0;

  lsType = 0;
  lsBTCntMax = 0;
  lsL2SlpMdp = 0;
  lsL2CntMax = 0;
  lsNuMin = 0.0;
  lsAdapt = 0;
  //lsNuMax = 0.0;

  regularization = 0;
  dampingSwitch = 0;
  lambda = 0.0;

  singularSmoothRati = 0.0;
  penaltyCoef = 0.0;
  penaltyUpperBound = 0.0;
  penaltyLowerBound = 0.0;
  smoothingRatio = 0.0;

  //LagMultMin = 0.0;
  //LagMultMax = 0.0;
  //LagMult = 0.0;

  // =============================================================
  std::ifstream ifs(fileName.c_str(), std::ios::in);

  if (! ifs.is_open()) {
    std::cout << "error opening " << fileName << std::endl;
    std::exit (1);
  }
  const long bufSize = 256;
  char buf[bufSize];
  std::string s;
  while (ifs) {
    memset(buf,'\0',bufSize);
    ifs.getline(buf,bufSize,'\n');
    if (*buf=='*') continue;  // comment line
    s = charToString(buf);
    if (s.size()==0) continue;  // blank line
    std::string key, val;
    sperateKeyVal(s, key, val);
    paraMap.insert(std::pair<std::string,std::string>(key,val));
  }
  ifs.close();


  // ==================================================================

  // readset(paraMap, "BroydenSwitch", BroydenSwitch);
  // assertVal("BroydenSwitch", BroydenSwitch >= 0 && BroydenSwitch <= 1);

  readset(paraMap, "expectedValue", expectedValue);
  assertVal("expectedValue", expectedValue == 0 || expectedValue == 1);

  readset(paraMap, "normalization", normalization);
  assertVal("normalization", normalization == 1 || normalization == 2);

  readset(paraMap, "normSwitch", vecNormSwitch);
  assertVal("normSwitch", vecNormSwitch == 1 || vecNormSwitch == 2);

  readset(paraMap, "weightMatSwitch", weightMatSwitch);
  assertVal("weightMatSwitch", weightMatSwitch == 0 || weightMatSwitch == 1);

  readset(paraMap, "nlTransSwitch", nlTransSwitch);
  assertVal("nlTransSwitch", nlTransSwitch >= 0);

  readset(paraMap, "regularization", regularization);
  assertVal("regularization", regularization >= 0 && regularization <= 3);

  readset(paraMap, "dampingSwitch", dampingSwitch);
  //assertVal("dampingSwitch", dampingSwitch >= 0 && dampingSwitch <= 2);
  assertVal("dampingSwitch", dampingSwitch <= 2);

  readset(paraMap, "singularSmoothRati", singularSmoothRati);
  assertVal("singularSmoothRati", singularSmoothRati >= 0.0);

  readset(paraMap, "penaltyUpperBound", penaltyUpperBound);
  readset(paraMap, "penaltyLowerBound", penaltyLowerBound);
  assertVal("penaltyLowerBound", penaltyLowerBound > 0.0);
  assertVal("penaltyLowerBound > penaltyUpperBound", penaltyLowerBound <= penaltyUpperBound);

  readset(paraMap, "penaltySmoothRati", smoothingRatio);
  assertVal("penaltySmoothRati", smoothingRatio >= 0.0);

  readset(paraMap, "lsType", lsType);
  assertVal("lsType", lsType >= 1 && lsType <= 3);

  readset(paraMap, "lsAdapt", lsAdapt);
  assertVal("lsAdapt", lsAdapt == 0 || lsAdapt == 1);
  if (lsAdapt == 0)
  {
    readset(paraMap, "lsNuMin", lsNuMin);
    assertVal("lsNuMin", lsNuMin > 0.0);
  }

  if (lsType == 1 || lsType == 3)
  {
    readset(paraMap, "lsBTCntMax", lsBTCntMax);
    assertVal("lsBTCntMax", lsBTCntMax >= 0);
  }
  if (lsType == 2 || lsType == 3)
  {
    readset(paraMap, "lsL2CntMax", lsL2CntMax);
    assertVal("lsL2CntMax", lsL2CntMax >= 1);

    readset(paraMap, "lsL2SlpMdp", lsL2SlpMdp);
    assertVal("lsL2SlpMdp", lsL2SlpMdp == 1 || lsL2SlpMdp == 2);
  }

  //readset(paraMap, "lsNuMax", lsNuMax);
  //assertVal("lsNuMax", lsNuMax > lsNuMin);

  readset(paraMap, "misFitAbs", misFitAbs);
  assertVal("misFitAbs", misFitAbs > 0.0 && misFitAbs < 1.0);

  readset(paraMap, "misFitRel", misFitRel);
  assertVal("misFitRel", misFitRel > 0.0 && misFitRel < 1.0);

  readset(paraMap, "cParamRel", cParamRel);
  assertVal("cParamRel", cParamRel > 0.0 && cParamRel < 1.0);

  readset(paraMap, "minIterCnt", iterMin);
  readset(paraMap, "maxIterCnt", iterMax);
  assertVal("minIterCnt", iterMin > 0);
  assertVal("minIterCnt > maxIterCnt", iterMin < iterMax);

}




