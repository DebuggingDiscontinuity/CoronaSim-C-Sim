

#include "newton.h"
#include "solver_lapack.h"
#include "env_vars.h"

// ===============================================================
//                     public
// ===============================================================



void GaussNewton::Initialize(long numMsr, long numDoF)
{

  //paramOptimize.readParameters("solver.ini");

  numMsrMbr   = numMsr;
  numDOFMbr   = numDoF;

  if (paramOptimize.normalization == 1)  // Relative
  {
    JacobianMat = new std::complex<double>[numMsrMbr*numDOFMbr];
  }
  else if (paramOptimize.normalization == 2)  // Absolute
  {
  }

  HessianMat    = new std::complex<double>[numDOFMbr*numDOFMbr];
  HessianRegMat = new std::complex<double>[numDOFMbr*numDOFMbr];

  GradientVec   = new std::complex<double>[numDOFMbr];
  NewtonStepVec = new std::complex<double>[numDOFMbr];
  //UncertaintyMat = new double[numDOFMbr*numDOFMbr];

  contrParamMbr = new std::complex<double>[numDOFMbr];
  contrPriorMbr = new std::complex<double>[numDOFMbr];
  paramJumpMbr  = new std::complex<double>[numDOFMbr];

  fwdSimulatedMbr  = new std::complex<double>[numMsrMbr];
  fwdSimulatedCrt  = new std::complex<double>[numMsrMbr];

  paramBoundMaxMbr = ZONE;
  paramBoundMinMbr = ZZERO;

  if (paramOptimize.expectedValue == 0) paramExpectedMbr = ZZERO;
  else                                  paramExpectedMbr = ZONE;

}

void GaussNewton::Prepare(std::complex<double> * SimMat, std::complex<double> * MsrVec)
{

  systmMatMbr = SimMat;

  measrVecMbr = MsrVec;
  measrVecNormMbr = getVectorNorm2(measrVecMbr, numMsrMbr);

  jacbHessEvaluate();

  for (long ii = 0; ii < numDOFMbr; ++ii) paramJumpMbr[ii] = ZZERO;

  misFitAbsMbr.assign(numMsrMbr, ZZERO);
  misFitRelMbr.assign(numMsrMbr, ZZERO);
  mFitAbsNorm2Mbr = 0.0;
  mFitRelNorm2Mbr = 0.0;
  mFitAbsRMSMbr   = 0.0;
  mFitRelRMSMbr   = 1.0;
  costRelatMbr    = 1.0;

  SensitivityMbr.assign(numDOFMbr, 0.0);
  for (long jj = 0; jj < numDOFMbr; ++jj)  // Column
  {
    for (long ii = 0; ii < numMsrMbr; ++ii)  // Row
    {
      SensitivityMbr[jj] += std::norm(JacobianMat[ii*numDOFMbr + jj]);
    }
    SensitivityMbr[jj] = std::sqrt(SensitivityMbr[jj]);
    //SensitivityMbr[jj] = sqrt(SensitivityMbr[jj] / numMsrMbr);
  }

}

void GaussNewton::Gauss_Newton(long gnCallCnt, std::complex<double> * SlnVec)
{

  gnCntMbr = gnCallCnt;

  if (gnCntMbr == 0) for (long ii = 0; ii < numDOFMbr; ++ii) contrParamMbr[ii] = ZZERO;//ZONE;
  else               for (long ii = 0; ii < numDOFMbr; ++ii) contrParamMbr[ii] = SlnVec[ii];


  costFuncEvaluate(true);
  //initCostFun = costFuncMbr;

  std::cout << std::scientific;
  std::cout << std::endl;
  std::cout << "   misfit: Absolute RMS = " << mFitAbsRMSMbr << " -> " << paramOptimize.misFitAbs << std::endl;
  std::cout << "   misfit: Relative RMS = " << mFitRelRMSMbr << " -> " << paramOptimize.misFitRel << std::endl;
  std::cout << "   params: Relative Err = " << 1.0 << " -> " << paramOptimize.cParamRel << std::endl << std::endl;
  std::cout << "   cost Function:  C(x) = " << costFuncMbr << std::endl;
  std::cout.unsetf(std::ios_base::floatfield);

  bool calCost;
  newtonIterMbr = 0;
  do
  {
    ++newtonIterMbr;

    std::cout << "\n\n=============================================";
    std::cout << "\nNewton iteration: " << newtonIterMbr << std::endl;

    // --------------------------------------
    // Save data at previous iteration
    costFuncPre = costFuncMbr;

    for (long ii = 0; ii < numDOFMbr; ++ii) contrPriorMbr[ii] = contrParamMbr[ii];

    // Set the minimum search length to the current relative RMS
    if (paramOptimize.lsAdapt == 1)
      paramOptimize.lsNuMin = mFitRelRMSMbr;
    // --------------------------------------

    dampingEvaluate();
    gradCostEvaluate();

    if (paramOptimize.dampingSwitch < 0)
    {
      //jacobianSVDEvaluate();
    }
    else
    {
      hessCostEvaluate();
      newtonStepSolver();
    }

    //nu0Mbr = 1.0;
    //updateEstimation();
    //costFuncEvaluate(true);

    calCost = lineSearchUpdate();
    //incremtSafeGuard();
    costFuncEvaluate(calCost);

  } while (!convergenceTest());

  for (long ii = 0; ii < numDOFMbr; ++ii) SlnVec[ii] = contrParamMbr[ii];
}

void GaussNewton::Finalize()
{
  if (paramOptimize.normalization == 1)
    delete[] JacobianMat;

  delete[] HessianMat;
  delete[] HessianRegMat;

  delete[] GradientVec;
  delete[] NewtonStepVec;
  //delete[] UncertaintyMat;

  delete[] contrParamMbr;
  delete[] contrPriorMbr;
  delete[] paramJumpMbr;

  delete[] fwdSimulatedMbr;
  delete[] fwdSimulatedCrt;
}





// ===============================================================
//                     private
// ===============================================================


void GaussNewton::jacbHessEvaluate()
{
  std::cout << std::endl;
  std::cout << "   Evaluating Jacobian and Hessian matrices ..." << std::endl;

  if (paramOptimize.normalization == 1)  // Relative
    for (long ii = 0; ii < numMsrMbr; ++ ii)
      for (long jj = 0; jj < numDOFMbr; ++ jj)
        JacobianMat[ii*numDOFMbr+jj] = systmMatMbr[ii*numDOFMbr+jj] / measrVecMbr[ii];

  else if (paramOptimize.normalization == 2)  // Absolute
    JacobianMat = systmMatMbr;

  for (long ii = 0; ii < numDOFMbr*numDOFMbr; ++ii) HessianMat[ii] = 0.0;

  // CBLAS_TRANSPOSE transa
  // Specifies the form of op(A) used in the matrix multiplication:
  //  if transa=CblasNoTrans, then op(A) = A;
  //  if transa=CblasTrans, then op(A) = AT;
  //  if transa=CblasConjTrans, then op(A) = AH.
  CBLAS_TRANSPOSE transa = CblasConjTrans;

  // CBLAS_TRANSPOSE transb
  // Specifies the form of op(B) used in the matrix multiplication:
  //  if transb=CblasNoTrans, then op(B) = B;
  //  if transb=CblasTrans, then op(B) = BT;
  //  if transb=CblasConjTrans, then op(B) = BH.
  CBLAS_TRANSPOSE transb = CblasNoTrans;

  double alpha = 1.0;
  double beta  = 0.0;

  // C := alpha*op(A)*op(B) + beta*C
  cblas_zgemm ( CblasRowMajor, transa, transb, numDOFMbr, numDOFMbr, numMsrMbr,
                &alpha, JacobianMat, numMsrMbr, JacobianMat, numDOFMbr, &beta, HessianMat, numDOFMbr);

  // Calculate the damping coefficient
  if (paramOptimize.dampingSwitch == 0)
  {
    long N = numDOFMbr<numMsrMbr ? numDOFMbr : numMsrMbr;

    std::complex<double> * JacobianTmp;
    JacobianTmp = new std::complex<double>[numMsrMbr*numDOFMbr];
    for (long ii = 0; ii < numMsrMbr*numDOFMbr; ++ii) JacobianTmp[ii] = JacobianMat[ii];

    double *SingularVal;         // singular values (nonincreasing, S(i) >= S(i+1))
    SingularVal = new double[N]; // min(M,N)

    ls.singularValue(numMsrMbr, numDOFMbr, N, JacobianTmp, SingularVal);

    double sigMax, sigMin, rCondJac;
    sigMax = SingularVal[0];
    sigMin = SingularVal[N - 1];
    if (sigMin < 1E-200) sigMin = 1E-200;
    rCondJac = sigMin / sigMax;

    std::cout << std::scientific;
    std::cout << "      Cond(Jacobian) = " << 1.0 / rCondJac << std::endl;
    std::cout.unsetf(std::ios_base::floatfield);

    // Choice 1
    double bu = log10(sigMax);
    double bl = log10(sigMin);
    double db = bu - bl;
    paramOptimize.lambdaBase = pow(10.0, bl + db * paramOptimize.singularSmoothRati);

    // Choice 2
    //paramOptimize.lambda = sigMax * rCondThresCnstMbr * costFuncMbr / numDOFMbr;
    //paramOptimize.lambda = sigMax * rCondThresCnstMbr * sqrt(misFitNorm2Mbr / numMsrMbr);

    delete [] JacobianTmp;
    delete [] SingularVal;
  }
  else if (paramOptimize.dampingSwitch == 1)
  {
    std::complex<double> * HessianTmp;
    HessianTmp = new std::complex<double>[numDOFMbr*numDOFMbr];
    for (long ii = 0; ii < numDOFMbr*numDOFMbr; ++ii) HessianTmp[ii] = HessianMat[ii];

    double *eigvalue;
    eigvalue = new double[numDOFMbr];

    ls.zeigen_symm(numDOFMbr, HessianTmp, eigvalue);

    double eigMax, eigMin, rCondHess;
    eigMax = eigvalue[numDOFMbr - 1];
    eigMin = eigvalue[0];
    if (eigMin < 1E-200) eigMin = 1E-200;
    rCondHess = eigMin / eigMax;

    std::cout << std::scientific;
    std::cout << "      Cond(Hessian) = " << 1.0 / rCondHess << std::endl;
    std::cout.unsetf(std::ios_base::floatfield);

    if (rCondHess < rCondThresCnstMbr)
      paramOptimize.lambdaBase = eigMax * rCondThresCnstMbr;
    else
      paramOptimize.lambdaBase = 0.0;

    delete[] HessianTmp;
    delete[] eigvalue;
  }
  else if (paramOptimize.dampingSwitch == 2)
  {
    //paramOptimize.lambda = costFuncMbr / (numDOFMbr * 0.2)*(numDOFMbr * 0.2); //MIN
    //paramOptimize.lambda = costFuncMbr / numDOFMbr/1E6;
    //paramOptimize.lambda = costFuncMbr / (numDOFMbr * 0.01);

    double bu = log10(paramOptimize.penaltyUpperBound);
    double bl = log10(paramOptimize.penaltyLowerBound);
    double db = bu - bl;
    //paramOptimize.penaltyCoef = pow(10.0, bl + db * paramOptimize.smoothingRatio);
    paramOptimize.lambdaBase = pow(10.0, bl + db * paramOptimize.smoothingRatio);
  }

}


void GaussNewton::costFuncEvaluate(bool calCostIpt)
{
  if (calCostIpt)
    simulatedEvaluate(contrParamMbr, fwdSimulatedMbr);

  costFuncMbr = getCostFunction();

  for (long ii = 0; ii < numMsrMbr; ++ ii) fwdSimulatedCrt[ii] = fwdSimulatedMbr[ii];
}

void GaussNewton::dampingEvaluate()
{
  std::cout << std::endl;
  std::cout << "   Evaluating Damping coefficient ..." << std::endl;

  // Calculate the damping coefficient
  if (paramOptimize.dampingSwitch == 0)
  {
    paramOptimize.lambda = paramOptimize.lambdaBase * costFuncMbr / numDOFMbr;
  }
  else if (paramOptimize.dampingSwitch == 1)
  {
    paramOptimize.lambda = paramOptimize.lambdaBase * costFuncMbr / numDOFMbr;
  }
  else if (paramOptimize.dampingSwitch == 2)
  {
    //paramOptimize.lambda = costFuncMbr / (numDOFMbr * paramOptimize.penaltyCoef);
    paramOptimize.lambda = paramOptimize.lambdaBase * costFuncMbr / numDOFMbr;
  }

  std::cout << std::scientific;
  //std::cout << "      Penalty delta = " << paramOptimize.penaltyCoef << std::endl;
  std::cout << "      Penalty delta = " << paramOptimize.lambdaBase << std::endl;
  std::cout << "      Damping coefficient = " << paramOptimize.lambda << std::endl;
  std::cout.unsetf(std::ios_base::floatfield);
}

void GaussNewton::gradCostEvaluate()
{
  std::cout << std::endl;
  std::cout << "   Evaluating gradient of cost function grad(C) ..." << std::endl;

  for (long ii = 0; ii < numDOFMbr; ++ii) GradientVec[ii] = 0.0;

  // CBLAS_TRANSPOSE transa
  // Specifies the form of op(A) used in the matrix multiplication:
  //  if transa=CblasNoTrans, then op(A) = A;
  //  if transa=CblasTrans, then op(A) = AT;
  //  if transa=CblasConjTrans, then op(A) = AH.
  CBLAS_TRANSPOSE transa = CblasConjTrans;

  double alpha = 1.0;
  double beta  = 0.0;

  // y := alpha*A*x + beta*y
  if (paramOptimize.normalization == 1)  // Relative
  {
    cblas_zgemv ( CblasRowMajor, transa, numMsrMbr, numDOFMbr, &alpha, JacobianMat, numDOFMbr, misFitRelMbr.data(), 1, &beta, GradientVec, 1);
  }
  else if (paramOptimize.normalization == 2)  // Absolute
  {
    cblas_zgemv ( CblasRowMajor, transa, numMsrMbr, numDOFMbr, &alpha, JacobianMat, numDOFMbr, misFitAbsMbr.data(), 1, &beta, GradientVec, 1);
  }

  double lowerBound = 1E-3;
  if (paramOptimize.regularization == 0) // Identity: Levenberg's algorithm
  {
    for (long ii = 0; ii < numDOFMbr; ++ii)
    {
      GradientVec[ii] += paramOptimize.lambda * (contrParamMbr[ii] - paramExpectedMbr);
    }
  }
  else if (paramOptimize.regularization == 1) // Log of parameter
  {
    for (long ii = 0; ii < numDOFMbr; ++ii)
    {
      if (std::abs(contrParamMbr[ii]) < lowerBound)
        GradientVec[ii] += paramOptimize.lambda * std::log(contrParamMbr[ii]) / lowerBound;
      else
        GradientVec[ii] += paramOptimize.lambda * std::log(contrParamMbr[ii]) / contrParamMbr[ii];
    }
  }
  else if (paramOptimize.regularization == 2) // Sensitivity: Levenberg-Marquardt algorithm (LMA)
  {
    std::complex<double> paraTmp;
    for (long ii = 0; ii < numDOFMbr; ++ii)
    {
      if (std::abs(SensitivityMbr[ii]) < lowerBound)
        paraTmp = std::complex<double>(lowerBound,0.0);
      else
        paraTmp = SensitivityMbr[ii];

      GradientVec[ii] += paramOptimize.lambda * paraTmp * (contrParamMbr[ii] - paramExpectedMbr);
    }
  }
  else if (paramOptimize.regularization == 3) // Log of parameter, LMA
  {
    std::complex<double> paraTmp;
    for (long ii = 0; ii < numDOFMbr; ++ii)
    {
      if (std::abs(SensitivityMbr[ii]) < lowerBound)
        paraTmp = std::complex<double>(lowerBound,0.0);
      else
        paraTmp = SensitivityMbr[ii];

      if (std::abs(contrParamMbr[ii]) < lowerBound)
        paraTmp /= lowerBound;
      else
        paraTmp /= contrParamMbr[ii];

      GradientVec[ii] += paramOptimize.lambda * std::log(contrParamMbr[ii]) * paraTmp;
    }
  }

}


void GaussNewton::hessCostEvaluate()
{
  std::cout << std::endl;
  std::cout << "   Evaluating Hessian matrix grad(grad(C)) ..." << std::endl;

  // Add regularizer to the Hessian
  for (long ii = 0; ii < numDOFMbr*numDOFMbr; ++ii) HessianRegMat[ii] = HessianMat[ii];

  double lowerBound = 1E-3;
  if (paramOptimize.regularization == 0) // Identity: Levenberg's algorithm
  {
    for (long ii = 0; ii < numDOFMbr; ++ii)
    {
      HessianRegMat[ii*numDOFMbr + ii] += paramOptimize.lambda;
    }
  }
  else if (paramOptimize.regularization == 1) // Log of parameter
  {
    std::complex<double> paraTmp;
    for (long ii = 0; ii < numDOFMbr; ++ii)
    {
      if (std::abs(contrParamMbr[ii]) < lowerBound)
        paraTmp = std::complex<double>(lowerBound*lowerBound,0.0);
      else
        paraTmp = contrParamMbr[ii]*contrParamMbr[ii];
      HessianRegMat[ii*numDOFMbr + ii] += paramOptimize.lambda / paraTmp;
    }
  }
  else if (paramOptimize.regularization == 2) // Sensitivity: Levenberg-Marquardt algorithm (LMA)
  {
    //double scaleFac = paramOptimize.penaltyCoef * paramOptimize.penaltyCoef * numDOFMbr / initCostFun;
    std::complex<double> paraTmp;
    for (long ii = 0; ii < numDOFMbr; ++ii)
    {
      if (std::abs(SensitivityMbr[ii]) < lowerBound)
        paraTmp = std::complex<double>(lowerBound,0.0);
      else
        paraTmp = SensitivityMbr[ii];
      HessianRegMat[ii*numDOFMbr + ii] += paramOptimize.lambda * paraTmp;
    }
  }
  else if (paramOptimize.regularization == 3) // Log of parameter, LMA
  {
    //double scaleFac = paramOptimize.penaltyCoef * paramOptimize.penaltyCoef * numDOFMbr / initCostFun;
    std::complex<double> paraTmp;
    for (long ii = 0; ii < numDOFMbr; ++ii)
    {
      if (std::abs(SensitivityMbr[ii]) < lowerBound)
        paraTmp = std::complex<double>(lowerBound,0.0);
      else
        paraTmp = SensitivityMbr[ii];
      if (std::abs(contrParamMbr[ii]) < lowerBound)
        paraTmp /= lowerBound * lowerBound;
      else
        paraTmp /= std::norm(contrParamMbr[ii]);
      HessianRegMat[ii*numDOFMbr + ii] += paramOptimize.lambda * paraTmp;
    }
  }
}


void GaussNewton::newtonStepSolver()
{
  std::cout << std::endl;
  std::cout << "   Solving for Newton step ..." << std::endl;

  for (int ii = 0; ii < numDOFMbr; ++ii) NewtonStepVec[ii] = -GradientVec[ii];

  ls.solve(numDOFMbr, HessianRegMat, NewtonStepVec);
}

/*
void GaussNewton::jacobianSVDEvaluate()
{

  std::cout << std::endl;
  std::cout << "   Evaluating Damping coefficient ..." << std::endl;

  // computing the SVD A = U \sigma V^t, A is an MxN matrix
  char JOBU = 'O';
  char JOBVT = 'S';
  long M = numMsrMbr;
  long N = numDOFMbr;
  long LDA = M;
  double *SingularVal;         // singular values (nonincreasing, S(i) >= S(i+1))
  SingularVal = new double[N]; // min(M,N)
  double *UMat;                // U in the SVD, not used here because JOBU == 'O'
  UMat = new double[1];        // U is stored in Jacobian !!!!!
  long LDU = M;             // leading dimension of U
  double *VtMat;               // V^t in the SVD
  VtMat = new double[N*N];     // N*N
  long LDVT = N;            // leading dimension of V^t
  long LWORK;               // dimension of WORK
  LWORK = max(3 * min(M, N) + max(M, N), 5 * min(M, N)) + 2;
  double *WORK;                // workspace
  WORK = new double[LWORK];
  long INFO;

  dgesvd_(&JOBU, &JOBVT, &M, &N, JacobianMat, &LDA, SingularVal, UMat, &LDU, VtMat, &LDVT,
          WORK, &LWORK, &INFO);

  if (INFO != 0)
  {
    std::cout << "\nGaussNewton::jacobianSVDEvaluate -- dgesvd_ error" << std::endl << std::endl;
    exit(1);
  }
  else
  {
    double sigMax, sigMin, rCondJac;
    sigMax = SingularVal[0];
    sigMin = SingularVal[numDOFMbr - 1];
    if (sigMin < 1E-12) sigMin = 1E-12;
    rCondJac = sigMin / sigMax;
    std::cout << "      Cond(Jacobian) = " << 1.0 / rCondJac << std::endl;

    // Choice 1
    double bu = log10(sigMax);
    double bl = log10(sigMin);
    double db = bu - bl;
    paramOptimize.lambda = pow(10.0, bl + db * paramOptimize.singularSmoothRati);
    paramOptimize.lambda *= costFuncMbr / numDOFMbr;

    // Choice 2
    //paramOptimize.lambda = sigMax * rCondThresCnstMbr * costFuncMbr / numDOFMbr;
    //paramOptimize.lambda = sigMax * rCondThresCnstMbr * sqrt(misFitNorm2Mbr / numMsrMbr);

    std::cout << std::scientific;
    std::cout << "      Damping coefficient = " << paramOptimize.lambda << std::endl;
    std::cout.unsetf(std::ios_base::floatfield);
  }

  // ----------------------------------------------------------------
  // ----------------------------------------------------------------

  std::cout << std::endl;
  std::cout << "   Solving for Newton step ..." << std::endl;

  std::complex<double> * stepTmp;
  stepTmp = new std::complex<double>[numDOFMbr];
  for (long ii = 0; ii < numDOFMbr; ++ii)
  {
    stepTmp[ii] = ZZERO;
    NewtonStepVec[ii] = ZZERO;
  }

  char trans = 'H';
  long incX = 1;
  long incY = 1;
  double alpha = 1.0;
  double beta = 0.0;
  dgemv_(&trans, &numMsrMbr, &numDOFMbr, &alpha,
         JacobianMat, &numMsrMbr, misFitMbr, &incX, &beta, stepTmp, &incY);

  for (long ii = 0; ii < numDOFMbr; ++ii)
  {
    double rSig;
    rSig = 1.0 / (SingularVal[ii] + paramOptimize.lambda / SingularVal[ii]);
    stepTmp[ii] *= -rSig;
  }

  dgemv_(&trans, &numDOFMbr, &numDOFMbr, &alpha,
         VtMat, &numDOFMbr, stepTmp, &incX, &beta, NewtonStepVec, &incY);

  delete[] SingularVal;
  delete[] VtMat;
  delete[] UMat;
  delete[] WORK;
  delete[] stepTmp;

}
*/


bool GaussNewton::lineSearchUpdate()
{
  bool flag = true;

  if (paramOptimize.lsType == 1)  // Backtracking
  {
    if (paramOptimize.lsBTCntMax == 0)
    {
      nu0Mbr = 1.0;
      updateEstimation();
      flag = true;
    }
    else
      flag = lineSearchBT(false);
  }
  else if (paramOptimize.lsType == 2)  // L2 line search
  {
    flag = lineSearchL2(false);
  }
  else if (paramOptimize.lsType == 3)  // Hybrid
  {
    /*
    if (costFuncMbr > 0.1)
    flag = lineSearchL2(false);
    else
    flag = lineSearchBT(false);
    */

    if (paramOptimize.lsBTCntMax == 0)
      paramOptimize.lsBTCntMax = 1;
    flag = lineSearchL2(true);
  }

  return flag;
}


bool GaussNewton::lineSearchBT(bool l2Flag)
{
  std::cout << std::endl;
  std::cout << "   Performing backtracking line search ..." << std::endl;

  bool flag = true;

  if (!l2Flag)
  {
    std::complex<double> deltaCost;
    deltaCost = ZZERO;
    for (long ii = 0; ii < numDOFMbr; ++ii)
      deltaCost += std::conj(GradientVec[ii]) * NewtonStepVec[ii];

    std::cout << std::scientific;
    std::cout << "      deltaCostFunc: " << deltaCost << std::endl;
    std::cout.unsetf(std::ios_base::floatfield);

    aMbr = costFuncMbr;
    bMbr = deltaCost.real();
  }

  double aa, bb;
  double aTmp, bTmp;
  double nu12, nu22;
  double fNu1, fNu2;

  //if (!l2Flag) nu0Mbr = 1.0;
  nu0Mbr = 1.0;
  for (long lsCnt = 0; lsCnt < paramOptimize.lsBTCntMax; ++lsCnt)
  {
    std::cout << "      Line searching " << lsCnt + 1 << ": nu = " << nu0Mbr << std::endl;

    //if (!l2Flag || lsCnt != 0)
    //{
    updateEstimation();
    simulatedEvaluate(contrParamMbr, fwdSimulatedMbr);
    //}

    fNu1 = getCostFunction();
    nu1Mbr = nu0Mbr;

    if (fNu1 <= aMbr + alphaMbr * nu0Mbr * bMbr)
    {
      flag = false;
      break;
    }

    if (lsCnt == 0)//if (lsCnt < 1000)
    {
      cMbr = fNu1 - aMbr - nu1Mbr * bMbr;
      nu0Mbr = -bMbr * nu1Mbr * nu1Mbr / (2.0 * cMbr);
    }
    else
    {
      aTmp = fNu1 - aMbr - bMbr * nu1Mbr;
      bTmp = fNu2 - aMbr - bMbr * nu2Mbr;

      nu12 = nu1Mbr*nu1Mbr;
      nu22 = nu2Mbr*nu2Mbr;

      aa = (nu22 * aTmp - nu12 * bTmp) / (nu12 * nu22 * (nu1Mbr - nu2Mbr));
      bb = (-nu22 * nu2Mbr * aTmp + nu12 * nu1Mbr * bTmp) / (nu12 * nu22 * (nu1Mbr - nu2Mbr));

      nu0Mbr = (-bb + sqrt(bb * bb - 3.0 * aa * bMbr)) / (3.0 * aa);
    }

    fNu2 = fNu1;
    nu2Mbr = nu1Mbr;

    if (nu0Mbr < 0.1 * nu1Mbr)
    {
      nu0Mbr = 0.1 * nu1Mbr;
    }
    if (nu0Mbr < paramOptimize.lsNuMin)
    {
      nu0Mbr = paramOptimize.lsNuMin;
      break;
    }
    /*
    if (nu0Mbr > paramOptimize.lsNuMax)
    {
    nu0Mbr = paramOptimize.lsNuMax;
    break;
    }
    */
  }

  updateEstimation();

  if (!l2Flag)
  {
    std::cout << "      Line searching ends: nu = " << nu0Mbr << std::endl;
  }

  return flag;
}



bool GaussNewton::lineSearchL2(bool btFlag)
{}
/*
{

  std::cout << std::endl;
  std::cout << "   Performing secant L2 norm line search ..." << std::endl;

  bool flag = false;

  std::vector<std::vector<double> > simuData;
  std::vector<double>          costFunc;
  std::vector<double>          nuEstima;

  double fNu0, fNu1, fNu2;

  double deltaCost;
  deltaCost = 0.0;
  for (long ii = 0; ii < numDOFMbr; ++ii)
    deltaCost += GradientVec[ii] * NewtonStepVec[ii];

  std::cout << std::scientific;
  std::cout << "      deltaCostFunc: " << deltaCost << std::endl;
  std::cout.unsetf(std::ios_base::floatfield);

  aMbr = costFuncMbr;
  bMbr = deltaCost;

  if (paramOptimize.lsL2SlpMdp == 1)  // Initial Slope
  {
    double aa, bb;
    double aTmp, bTmp;
    double nu12, nu22;

    nu0Mbr = 1.0;
    for (long lsCnt = 0; lsCnt < paramOptimize.lsL2CntMax; ++lsCnt)
    {
      std::cout << "      Line searching " << lsCnt + 1 << ": nu = " << nu0Mbr << std::endl;

      updateEstimation();
      simulatedEvaluate(contrParamMbr, fwdSimulatedMbr);

      fNu1 = getCostFunction();
      nu1Mbr = nu0Mbr;

      simuData.push_back(fwdSimulatedMbr);
      costFunc.push_back(fNu1);
      nuEstima.push_back(nu0Mbr);

      if (lsCnt == 0)
      {
        cMbr = fNu1 - aMbr - nu1Mbr * bMbr;
        nu0Mbr = -bMbr * nu1Mbr * nu1Mbr / (2.0 * cMbr);
      }
      else
      {
        aTmp = fNu1 - aMbr - bMbr * nu1Mbr;
        bTmp = fNu2 - aMbr - bMbr * nu2Mbr;

        nu12 = nu1Mbr*nu1Mbr;
        nu22 = nu2Mbr*nu2Mbr;

        aa = (nu22 * aTmp - nu12 * bTmp) / (nu12 * nu22 * (nu1Mbr - nu2Mbr));
        bb = (-nu22 * nu2Mbr * aTmp + nu12 * nu1Mbr * bTmp) / (nu12 * nu22 * (nu1Mbr - nu2Mbr));

        nu0Mbr = (-bb + sqrt(bb * bb - 3.0 * aa * bMbr)) / (3.0 * aa);
      }

      fNu2 = fNu1;
      nu2Mbr = nu1Mbr;

      if (nu0Mbr < 0.1 * nu1Mbr)
      {
        nu0Mbr = 0.1 * nu1Mbr;
      }
      if (nu0Mbr < paramOptimize.lsNuMin)
      {
        nu0Mbr = paramOptimize.lsNuMin;
      }
      /-*
      if (nu0Mbr > paramOptimize.lsNuMax)
      {
      nu0Mbr = paramOptimize.lsNuMax;
      break;
      }
      *-/
    }
  }
  else if (paramOptimize.lsL2SlpMdp == 2)  // Mid-point Value
  {
    nu2Mbr = 0.0;  // Old
    nu1Mbr = 1.0;  // New
    fNu2 = costFuncMbr; // Cost at Old

    double delNu, delFNu1, delFNu2, del2FNu;
    double nuEst;
    for (long lsCnt = 0; lsCnt < paramOptimize.lsL2CntMax; ++lsCnt)
    {
      std::cout << "      Line searching " << lsCnt + 1 << ": nu = " << nu1Mbr << std::endl;

      // compute the cost function at the midpoint
      nu0Mbr = 0.5 * (nu1Mbr + nu2Mbr);  // Mid
      updateEstimation();
      simulatedEvaluate(contrParamMbr, fwdSimulatedMbr);

      fNu0 = getCostFunction();  // Cost at Mid

      simuData.push_back(fwdSimulatedMbr);
      costFunc.push_back(fNu0);
      nuEstima.push_back(nu0Mbr);

      // compute the cost function at the new step
      nu0Mbr = nu1Mbr;  // New
      updateEstimation();
      simulatedEvaluate(contrParamMbr, fwdSimulatedMbr);

      fNu1 = getCostFunction();  // Cost at New

      simuData.push_back(fwdSimulatedMbr);
      costFunc.push_back(fNu1);
      nuEstima.push_back(nu0Mbr);

      delNu = nu1Mbr - nu2Mbr;
      delFNu1 = (3.0*fNu1 - 4.0*fNu0 + 1.0*fNu2) / delNu;
      delFNu2 = (-3.0*fNu2 + 4.0*fNu0 - 1.0*fNu1) / delNu;
      del2FNu = (delFNu1 - delFNu2) / delNu;

      // compute the search direction -- always go downhill
      if (del2FNu > 0.0)
        nuEst = nu1Mbr - delFNu1 / del2FNu;
      else
        nuEst = nu1Mbr + delFNu1 / del2FNu;

      if (nuEst < paramOptimize.lsNuMin)
      {
        nuEst = paramOptimize.lsNuMin;
      }
      /-*
      if (nuEst > paramOptimize.lsNuMax)
      {
      nuEst = paramOptimize.lsNuMax;
      break;
      }
      *-/

      // compute the new state of the line search
      nu2Mbr = nu1Mbr;  // Old
      nu1Mbr = nuEst;   // New
      fNu2 = fNu1;    // Cost at Old
    }
    nu0Mbr = nuEst;
  }

  updateEstimation();
  simulatedEvaluate(contrParamMbr, fwdSimulatedMbr);

  fNu0 = getCostFunction();

  simuData.push_back(fwdSimulatedMbr);
  costFunc.push_back(fNu0);
  nuEstima.push_back(nu0Mbr);

  double costMin = costFunc[0];
  long    minIndx = 0;
  for (long ii = 1; ii < costFunc.size(); ++ii)
  {
    if (costFunc[ii] < costMin)
    {
      costMin = costFunc[ii];
      minIndx = ii;
    }
  }
  copy(simuData[minIndx].begin(), simuData[minIndx].end(), fwdSimulatedMbr.begin());
  nu0Mbr = nuEstima[minIndx];

  updateEstimation();

  if (btFlag && costMin > aMbr + alphaMbr * nu0Mbr * bMbr)
  {
    flag = lineSearchBT(true);
  }

  fout << "      Line searching ends: nu = " << nu0Mbr << std::endl;
  std::cout << "      Line searching ends: nu = " << nu0Mbr << std::endl;
  fout << "      Forward evaluations: " << fwdBgn << " to " << fwdEvalCntMbr << std::endl;
  std::cout << "      Forward evaluations: " << fwdBgn << " to " << fwdEvalCntMbr << std::endl;

  return flag;
}
*/

void GaussNewton::incremtSafeGuard()
{

}


void GaussNewton::updateEstimation()
{
  std::complex<double> alpha;
  std::complex<double> alph2;
  std::complex<double> mx, mn, po, st;
  if (paramOptimize.nlTransSwitch == 1) // 1st transformation
  {
    for (long ii = 0; ii < numDOFMbr; ++ii)
    {
      mx = paramBoundMaxMbr;
      mn = paramBoundMinMbr;
      po = contrPriorMbr[ii];
      st = NewtonStepVec[ii];

      alpha = (po - mn) * (mx - po) + (mx - mn) * nu0Mbr * st / 2.0;
      alph2 = alpha * alpha;
      if (std::abs(alph2) > 1E-16)
      {
        contrParamMbr[ii] = mn + (mx - mn) * alph2 / (alph2 + (po - mn) * pow((mx - po), 3.0));
      }
      else
      {
        //              write(*, *) 'alpha=', alpha
        //chwang
        //        if (abs(vo(i) - vmn(i))<0.001) then
        //        vo(i) = 1.05*vmn(i)
        //        if (vo(i)<0.001) vo(i) = 0.001
        //        end if
        //
        //        if (abs(vo(i) - vmx(i))<0.001) then
        //        vo(i) = 0.95*vmx(i)
        //        if (vo(i)<0.001) vo(i) = 0.001
        //        end if
        //chwang
        //           stop
      }
    }
  }
  else if (paramOptimize.nlTransSwitch == 2) // 2nd transformation
  {
    for (long ii = 0; ii < numDOFMbr; ++ii)
    {
      mx = paramBoundMaxMbr;
      mn = paramBoundMinMbr;
      po = contrPriorMbr[ii];
      st = NewtonStepVec[ii];

      alpha = (mx - mn) / ((mx - po)*(po - mn));
      if (std::real(st) < 0.0)
      {
        contrParamMbr[ii] = (mx * (po - mn) * exp(alpha * nu0Mbr * st) + mn * (mx - po))
                            / ((po - mn) * exp(alpha * nu0Mbr * st) + (mx - po));
      }
      else
      {
        contrParamMbr[ii] = (mx * (po - mn) + mn * (mx - po) * exp(-alpha * nu0Mbr * st))
                            / ((po - mn) + (mx - po) * exp(-alpha * nu0Mbr * st));
      }
    }
  }
  else if (paramOptimize.nlTransSwitch == 3) // 3rd transformation
  {
    for (long ii = 0; ii < numDOFMbr; ++ii)
    {
      mx = paramBoundMaxMbr;
      mn = paramBoundMinMbr;
      po = contrPriorMbr[ii];
      st = NewtonStepVec[ii];

      alpha = std::sqrt((mx - po) * (po - mn));
      if (std::abs(alpha) > 1E-16)
      {
        contrParamMbr[ii] = (mx + mn) / 2.0
                            + (po - (mx + mn) / 2.0) * std::cos(nu0Mbr * st / alpha)
                            + alpha * std::sin(nu0Mbr * st / alpha);
      }
      else
      {
        //chwang
        //        if (abs(vo(i) - vmn(i))<0.001) then
        //        vo(i) = 1.05*vmn(i)
        //        if (vo(i)<0.001) vo(i) = 0.001
        //        end if
        //
        //        if (abs(vo(i) - vmx(i))<0.001) then
        //        vo(i) = 0.95*vmx(i)
        //        if (vo(i)<0.001) vo(i) = 0.001
        //        end if
        //chwang
      }
    }
  }
  else // Unconstraint minimization
  {
    for (long ii = 0; ii < numDOFMbr; ++ii)
    {
      contrParamMbr[ii] = contrPriorMbr[ii] + nu0Mbr * NewtonStepVec[ii];
      //if (std::real(contrParamMbr[ii]) < std::real(paramBoundMinMbr)) contrParamMbr[ii].real(paramBoundMinMbr.real());
      //if (std::real(contrParamMbr[ii]) > std::real(paramBoundMaxMbr)) contrParamMbr[ii].real(paramBoundMaxMbr.real());
    }
  }

  //for (long ii = 0; ii < numDOFMbr; ++ii)
  //{
  //  if (contrParamMbr[ii] < paramBoundMinMbr + safeStepMbr)
  //    contrParamMbr[ii] = paramBoundMinMbr + safeStepMbr;
  //  if (contrParamMbr[ii] > paramBoundMaxMbr - safeStepMbr)
  //    contrParamMbr[ii] = paramBoundMaxMbr - safeStepMbr;
  //}
}


bool GaussNewton::convergenceTest()
{
  bool convFlag = false;
  getParaJump(paramJumpMbr);
  double paraRel = getVectorNorm(paramJumpMbr, numDOFMbr) / getVectorNorm(contrParamMbr, numDOFMbr);
  costRelatMbr = fabs(costFuncMbr - costFuncPre) / costFuncMbr;

  std::cout << std::scientific;
  std::cout << "\n   misfit: Absolute RMS = " << mFitAbsRMSMbr << " -> " << paramOptimize.misFitAbs;
  std::cout << "\n   misfit: Relative RMS = " << mFitRelRMSMbr << " -> " << paramOptimize.misFitRel;
  std::cout << "\n   params: Relative Err = " << paraRel << " -> " << paramOptimize.cParamRel << std::endl;
  std::cout << "\n   cost Function:  C(x) = " << costFuncMbr;
  std::cout << "\n   Relative Error: dC/C = " << costRelatMbr << std::endl;
  std::cout << std::endl;
  std::cout.unsetf(std::ios_base::floatfield);

  if (newtonIterMbr < paramOptimize.iterMin)
  {
    convFlag = false;
  }
  else
  {
    if (mFitAbsRMSMbr <= paramOptimize.misFitAbs)
    {
      convFlag = true;
      std::cout << "\n\n======================================================" << std::endl;
      std::cout << "\nConvergence reason: absolute RMS error of the data mismatch" << std::endl;
    }
    else if (mFitRelRMSMbr <= paramOptimize.misFitRel)
    {
      convFlag = true;
      std::cout << "\n\n======================================================" << std::endl;
      std::cout << "\nConvergence reason: absolute RMS error of the data mismatch" << std::endl;
    }
    else if (paraRel <= paramOptimize.cParamRel)
    {
      convFlag = true;
      std::cout << "\n\n======================================================" << std::endl;
      std::cout << "\nConvergence reason: relative error of the control parameters" << std::endl;
    }
    else if (newtonIterMbr >= paramOptimize.iterMax)
    {
      convFlag = true;
      std::cout << "\n\n======================================================" << std::endl;
      std::cout << "\nDivergence reason: Newton iteration count" << std::endl;
    }
  }

  return convFlag;
}



// ===============================================================
//                   Bottom Level Functions
// ===============================================================


void GaussNewton::simulatedEvaluate(std::complex<double> * contrParamIpt, std::complex<double> * SimulatedOpt)
{
  // CBLAS_TRANSPOSE transa
  // Specifies the form of op(A) used in the matrix multiplication:
  //  if transa=CblasNoTrans, then op(A) = A;
  //  if transa=CblasTrans, then op(A) = AT;
  //  if transa=CblasConjTrans, then op(A) = AH.
  CBLAS_TRANSPOSE transa = CblasNoTrans;

  double alpha = 1.0;
  double beta  = 0.0;

  // y := alpha*A*x + beta*y
  cblas_zgemv ( CblasRowMajor, transa, numMsrMbr, numDOFMbr, &alpha, systmMatMbr, numDOFMbr, contrParamIpt, 1, &beta, SimulatedOpt, 1);
}



double GaussNewton::getCostFunction()
{
  double costFunc;

  for (long ii = 0; ii < numMsrMbr; ++ii)
  {
    misFitAbsMbr[ii] = fwdSimulatedMbr[ii] - measrVecMbr[ii];
    misFitRelMbr[ii] = fwdSimulatedMbr[ii] / measrVecMbr[ii] - 1.0;
  }

  mFitAbsNorm2Mbr = getVectorNorm2(misFitAbsMbr);
  mFitRelNorm2Mbr = getVectorNorm2(misFitRelMbr);

  mFitAbsRMSMbr = sqrt(mFitAbsNorm2Mbr / numMsrMbr);
  mFitRelRMSMbr = sqrt(mFitAbsNorm2Mbr / measrVecNormMbr);

  if (paramOptimize.normalization == 1)  // Relative
    costFunc = mFitRelNorm2Mbr / 2.0;
  else if (paramOptimize.normalization == 2)  // Absolute
    costFunc = mFitAbsNorm2Mbr / 2.0;

  return costFunc;
}



void GaussNewton::getParaJump(std::complex<double> * paraJumpIpt)
{
  for (long ii = 0; ii < numDOFMbr; ++ii)
  {
    paraJumpIpt[ii] = contrParamMbr[ii] - contrPriorMbr[ii];
  }
}


double GaussNewton::getVectorNorm(std::vector<double> & vecIpt)
{
  long vecLen = vecIpt.size();
  double vecNorm = 0.0;
  if (paramOptimize.vecNormSwitch == 1)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm += fabs(vecIpt[ii]);
    }
  }
  else if (paramOptimize.vecNormSwitch == 2)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm += vecIpt[ii] * vecIpt[ii];
    }
    vecNorm = sqrt(vecNorm);
  }
  return vecNorm;
}

double GaussNewton::getVectorNorm(std::vector<std::complex<double> > & vecIpt)
{
  long vecLen = vecIpt.size();
  double vecNorm = 0.0;
  if (paramOptimize.vecNormSwitch == 1)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm += std::abs(vecIpt[ii]);
    }
  }
  else if (paramOptimize.vecNormSwitch == 2)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm += std::norm(vecIpt[ii]);
    }
    vecNorm = std::sqrt(vecNorm);
  }
  return vecNorm;
}


double GaussNewton::getVectorNorm(double * vecIpt, long vecLen)
{
  double vecNorm = 0.0;
  if (paramOptimize.vecNormSwitch == 1)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm += fabs(vecIpt[ii]);
    }
  }
  else if (paramOptimize.vecNormSwitch == 2)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm += vecIpt[ii] * vecIpt[ii];
    }
    vecNorm = sqrt(vecNorm);
  }
  return vecNorm;
}

double GaussNewton::getVectorNorm(std::complex<double> * vecIpt, long vecLen)
{
  double vecNorm = 0.0;
  if (paramOptimize.vecNormSwitch == 1)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm += std::abs(vecIpt[ii]);
    }
  }
  else if (paramOptimize.vecNormSwitch == 2)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm += std::norm(vecIpt[ii]);
    }
    vecNorm = std::sqrt(vecNorm);
  }
  return vecNorm;
}


double GaussNewton::getVectorNorm2(std::vector<double> & vecIpt)
{
  long vecLen = vecIpt.size();
  double vecNorm2 = 0.0;
  if (paramOptimize.vecNormSwitch == 1)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm2 += fabs(vecIpt[ii]);
    }
    vecNorm2 *= vecNorm2;
  }
  else if (paramOptimize.vecNormSwitch == 2)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm2 += vecIpt[ii] * vecIpt[ii];
    }
  }
  return vecNorm2;
}

double GaussNewton::getVectorNorm2(std::vector<std::complex<double> > & vecIpt)
{
  long vecLen = vecIpt.size();
  double vecNorm2 = 0.0;
  if (paramOptimize.vecNormSwitch == 1)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm2 += std::abs(vecIpt[ii]);
    }
    vecNorm2 *= vecNorm2;
  }
  else if (paramOptimize.vecNormSwitch == 2)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm2 += std::norm(vecIpt[ii]);
    }
  }
  return vecNorm2;
}


double GaussNewton::getVectorNorm2(double * vecIpt, long vecLen)
{
  double vecNorm2 = 0.0;
  if (paramOptimize.vecNormSwitch == 1)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm2 += fabs(vecIpt[ii]);
    }
    vecNorm2 *= vecNorm2;
  }
  else if (paramOptimize.vecNormSwitch == 2)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm2 += vecIpt[ii] * vecIpt[ii];
    }
  }
  return vecNorm2;
}

double GaussNewton::getVectorNorm2(std::complex<double> * vecIpt, long vecLen)
{
  double vecNorm2 = 0.0;
  if (paramOptimize.vecNormSwitch == 1)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm2 += std::abs(vecIpt[ii]);
    }
    vecNorm2 *= vecNorm2;
  }
  else if (paramOptimize.vecNormSwitch == 2)
  {
    for (long ii = 0; ii < vecLen; ++ii)
    {
      vecNorm2 += std::norm(vecIpt[ii]);
    }
  }
  return vecNorm2;
}


