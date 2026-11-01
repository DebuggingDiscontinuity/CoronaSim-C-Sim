#include "kdirproblem.h"

kDirProblem::kDirProblem(std::shared_ptr<const ThroughputContainer> params)
         : params_(params)
{
    numberOfVariables_ = 2.0 * params_->dof_tot_mask;
    numberOfObjectives_ = params_->alphas.size(); 
    numberOfConstraints_ = params_->dof_tot_mask;
    problemName_ = "kDirProblem";

     lowerLimit_ = new double[numberOfVariables_];
  upperLimit_ = new double[numberOfVariables_];

  for(int iii=0;iii<numberOfVariables_;iii++)
  {
    lowerLimit_[iii] = -1.0; upperLimit_[iii] = 1.0;
  }

  solutionType_ = new RealSolutionType(this);
}

kDirProblem::~kDirProblem()
{
     delete [] lowerLimit_ ;
  delete [] upperLimit_ ;
  delete solutionType_ ;
}

double eval_one_alpha_circular_maskonly(
    double alpha_i,
    const std::vector<std::complex<double>>& maskCoeff,
    const ThroughputContext& params)
{
  const auto& L = *params.lyotCache;
  const auto& M = *params.maskCache;

  const double twoPiOverD = 2.0*M_PI / params.D;
  const std::complex<double> I(0.0,1.0);

  double total = 0.0;

  for (long t = 0; t < L.size(); ++t) {
    const double wtL = L.wtLyt[t];

    // Psi_A = exp(i * 2pi/D * alpha * (rLyt·u))
    const std::complex<double> Psi_A = std::exp(I * twoPiOverD * alpha_i * L.projLyt[t]);

    std::complex<double> integral = 0.0;

    for (long m = 0; m < M.size(); ++m) {
      const double wtM = M.wt[m];
      const double k = M.k[m];

      // circular kernel: kernel = Ak[m] * J0(|rLyt| * k)
      const double rk = L.rMag[t] * k;
      const double J0rk = J0(rk);
      const double kernel = M.Ak.empty() ? kernel_func(k, L.rMag[t], params.pupil_radius)
                                         : (M.Ak[m] * J0rk);

      const auto& jM = M.jMfun[m];
      const auto& dofs = M.coldofs[m];
      const std::complex<double> Mval = jM[0]*maskCoeff[dofs[0]] + jM[1]*maskCoeff[dofs[1]];

      integral += Mval * kernel * wtM;
    }

    total += std::norm(Psi_A - integral) * wtL;
  }

  return total;
}

double eval_one_alpha_general(
    double alpha_i,
    const std::vector<std::complex<double>>& maskCoeff,
    const ThroughputContext& params)
{
  const auto& L = *params.lyotCache;
  const auto& M = *params.maskCache;
  const auto& P = *params.pupilCache;

  const double twoPiOverD = 2.0*M_PI / params.D;
  const double cphi = std::cos(params.phi_i);
  const double sphi = std::sin(params.phi_i);
  const std::complex<double> I(0.0,1.0);

  double total = 0.0;

  for (long t = 0; t < L.size(); ++t) {
    nym::Vector<double,3> rLyt; rLyt = L.rLyt[t][0], L.rLyt[t][1], L.rLyt[t][2];
    const double wtL = L.wtLyt[t];

    const std::complex<double> Psi_A = std::exp(I * twoPiOverD * alpha_i * L.projLyt[t]);
    std::complex<double> integral = 0.0;

    for (long m = 0; m < M.size(); ++m) {
      const double rMsk = M.k[m];
      const double wtM  = M.wt[m];

      // pupil integral
      std::complex<double> kernel = 0.0;
      for (long q = 0; q < P.size(); ++q) {
        const auto& rP = P.rPil[q];
        const double wtP = P.wtPil[q];
        const auto& jP = P.jPfun[q];
        const auto& dofs = P.pildofs[q];

        nym::Vector<double,3> rPil; rPil = rP[0], rP[1], rP[2];

        const double projP = rP[0]*cphi + rP[1]*sphi;
        const std::complex<double> Psi_Ap = std::exp(I * twoPiOverD * alpha_i * projP);

        const double pilFunc = kernel_func(0, rLyt, rPil, rMsk);

        kernel += (jP[0]*params.eig_Vec[dofs[0]*params.num_eig + params.eigIdx] +
                   jP[1]*params.eig_Vec[dofs[1]*params.num_eig + params.eigIdx] +
                   jP[2]*params.eig_Vec[dofs[2]*params.num_eig + params.eigIdx])
                  * pilFunc * Psi_Ap * wtP;
      }

      const auto& jM = M.jMfun[m];
      const auto& dofM = M.coldofs[m];
      const std::complex<double> Mval = jM[0]*maskCoeff[dofM[0]] + jM[1]*maskCoeff[dofM[1]];

      integral += Mval * kernel * wtM;
    }

    total += std::norm(Psi_A - integral) * wtL;
  }

  return total;
}

void kDirProblem::evaluate(Solution *solution)
{
   Variable** vars = solution->getDecisionVariables();

  std::vector<std::complex<double>> maskCoeff(params_->dof_tot_mask);
  for (int i = 0; i < params_->dof_tot_mask; ++i) {
    double re = vars[2*i]->getValue();
    double im = vars[2*i+1]->getValue();
    maskCoeff[i] = {re, im};
  }

  std::vector<double> resid(params_->alphas.size(), 0.0);
  const bool useFast = params_->circularPupil && (params_->taskMode == TaskMode::MaskOnly);

  #pragma omp parallel for schedule(static)
  for (int a = 0; a < (int)params_->alphas.size(); ++a) {
    resid[a] = useFast
      ? eval_one_alpha_circular_maskonly(params_->alphas[a], maskCoeff, *params_)
      : eval_one_alpha_general(params_->alphas[a], maskCoeff, *params_);
  }

  for (int i = 0; i < (int)resid.size(); ++i) {
    if(alphas[i] >= 1.0) {solution->setObjective(i, -1.0*resid[i]);}
    else { solution->setObjective(i, resid[i]); }
  }

//   delete[]fx;
//   delete[]x;
  
}

void kDirProblem::evaluateConstraints(Solution *solution)
{
    double * constraint = new double[this->getNumberOfConstraints()];

    Variable** vars = solution->getDecisionVariables();


    int number = 0;
    double total = 0.0;
    for (int ii = 0; ii < this->getNumberOfConstraints(); ii++)
    {
        double re = vars[2*i]->getValue();
        double im = vars[2*i+1]->getValue();

        constraint[ii] = 1.0-(re^2 + im^2); //jMetalCpp, contraint >= 0 is fulfilled 

        if(constraint[ii] < 0.0)
        {
            number++;
            total+=constraint[ii];
        }
    }

    solution->setOverallContraintViolation(total);
    solution->setNumberOfViolatedConstraints(number);


}
