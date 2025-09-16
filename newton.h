#ifndef __NEWTON__
#define __NEWTON__

#include "params.h"
#include "solver_lapack.h"

class GaussNewton
{

public:

  OptimizationParameter paramOptimize;

  long gnCntMbr;

  long numMsrMbr;
  long numDOFMbr;

  std::complex<double> * measrVecMbr;


private:

  std::complex<double> * contrParamMbr;
  std::complex<double> * contrPriorMbr;
  std::complex<double> * paramJumpMbr;

  std::complex<double> * fwdSimulatedMbr;
  std::complex<double> * fwdSimulatedCrt;

  std::complex<double>   paramBoundMaxMbr;
  std::complex<double>   paramBoundMinMbr;
  std::complex<double>   paramExpectedMbr;

  double   measrVecNormMbr;

  std::vector<std::complex<double> > misFitAbsMbr,    misFitRelMbr;
  double                             mFitAbsNorm2Mbr, mFitRelNorm2Mbr;
  double                             mFitAbsRMSMbr,   mFitRelRMSMbr;
  double                             costRelatMbr;

  std::vector<double>                SensitivityMbr;

  double costFuncMbr;
  double costFuncPre;
  //double initCostFun;

  std::complex<double> * systmMatMbr;
  std::complex<double> * JacobianMat;
  std::complex<double> * GradientVec;
  std::complex<double> * HessianMat;
  std::complex<double> * HessianRegMat;
  std::complex<double> * NewtonStepVec;
  //std::complex<double> * UncertaintyMat;

  const double rCondThresCnstMbr = 1E-5;

  //const double safeStepMbr     = 0.0;//1E-7;


  // Line Search
  const double  alphaMbr = 1E-4;
  double        aMbr, bMbr, cMbr;
  double        nu0Mbr, nu1Mbr, nu2Mbr;

  long          newtonIterMbr;

  lapack_solver ls;



public:

  void Initialize(long numMsr, long numDoF);
  void Prepare(std::complex<double> * SimMat, std::complex<double> * MsrVec);
  void Gauss_Newton(long gnCallCnt, std::complex<double> * SlnVec);
  //void errorEstimator();
  void Finalize();

private:

  void jacbHessEvaluate();
  void costFuncEvaluate(bool calCostIpt);
  void dampingEvaluate();
  void gradCostEvaluate();
  void hessCostEvaluate();
  void newtonStepSolver();

  //void jacobianSVDEvaluate();

  bool lineSearchUpdate();
  bool lineSearchBT(bool l2Flag);
  bool lineSearchL2(bool btFlag);

  void incremtSafeGuard();
  void updateEstimation();
  bool convergenceTest();



  // ===============================================================
  //                   Bottom Level Functions
  // ===============================================================

  void   simulatedEvaluate(std::complex<double> * contrParamIpt, std::complex<double> * SimulatedOpt);
  double getCostFunction();
  void   getParaJump(std::complex<double> * paraJumpIpt);

  double getVectorNorm(std::vector<double> & vecIpt);
  double getVectorNorm(std::vector<std::complex<double> > & vecIpt);

  double getVectorNorm(double * vecIpt, long vecLen);
  double getVectorNorm(std::complex<double> * vecIpt, long vecLen);

  double getVectorNorm2(std::vector<double> & vecIpt);
  double getVectorNorm2(std::vector<std::complex<double> > & vecIpt);

  double getVectorNorm2(double * vecIpt, long vecLen);
  double getVectorNorm2(std::complex<double> * vecIpt, long vecLen);

};



#endif
