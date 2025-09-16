#include <iostream>
#include <complex>
#include <vector>
#include <cmath>
#include <string>
#include <cstdlib>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <set>
#include "env_vars.h"
#include "array.h"
#include "numeric.h"
#include "solver_krylov.h"
#include "mkl.h"
#include "mkl_pardiso.h"


//extern "C"
//{
//  void drive_zgmres_(int *n, int *nloc, int *m, int *lwork, std::complex<double> *work,int *irc, int *icntl,double *cntl,int *info, double *rinfo);
//}


void solver_krylov::init(int lIpt, int nvIpt, int nnIpt,
                         std::complex<double> *a,  int *ia,  int *ja,
                         std::complex<double> *a1, int *ia1, int *ja1,
                         std::complex<double> *a2, int *ia2, int *ja2,
                         std::complex<double> *a3, int *ia3, int *ja3)
{
  L   = lIpt;
  nv  = nvIpt;
  nn  = nnIpt;

  matA0 = a;
  matA1 = a1;
  matA2 = a2;
  matA3 = a3;

  iA0 = ia;
  iA1 = ia1;
  iA2 = ia2;
  iA3 = ia3;

  jA0 = ja;
  jA1 = ja1;
  jA2 = ja2;
  jA3 = ja3;

  tempVec3.resize(nn);
  tempVec2.resize(nn);
  tempVec1.resize(nv);

  s.init(6,nn,matA2,iA2,jA2,0);
}

void solver_krylov::init(int lIpt, int nIpt, std::complex<double> *a,  int *ia,  int *ja)
{
  L   = lIpt;
  nv  = nIpt;

  matA0 = a;
  iA0   = ia;
  jA0   = ja;
}


// BiCGstable(L)
void solver_krylov::BiCGstabL(std::vector<std::complex<double> > &rhs, std::vector<std::complex<double> > &sln)
{
  double err;
  double rhsAbs, rAbs;
  std::complex<double> alpha,beta,omiga,pho0,pho1,gama,sum;
  std::vector<std::complex<double> > r0(nv),Vgama(L+1),VgamaP(L+1),VgamaPP(L+1);
  std::vector<double>                sigma(L+1);
  std::vector<std::vector<std::complex<double> > > Uhat(L+1),Rhat(L+1);
  std::vector<std::vector<std::complex<double> > > tao(L+1);
  std::vector<std::complex<double> >               p(nv),  Aar(nv);
  int iterCnt = 0;

  for(int i=0;i<=L;++i)
  {
    Uhat[i].assign(nv,0);   //uhat0
    Rhat[i].assign(nv,0);
    tao[i].assign(L+1,0);
  }
  rhsAbs=vAbs(rhs);   //|b|

  //MVP(sln.data(), Aar.data());

  Aar.assign(nv,0.0);
  Minus(rhs,Aar,Rhat[0]);     //r0
  pho0=1;
  alpha=0;
  omiga=1;
  r0=Rhat[0];            //r0bar

  while (true)
  {
    pho0=-omiga*pho0;
    for(int j=0;j<=L-1;++j)
    {
      pho1=vDot(r0,Rhat[j]);
      beta=alpha*pho1/pho0;
      pho0=pho1;
      for(int i=0;i<=j;++i)
      {
        Multiply(Uhat[i],beta,p);
        Minus(Rhat[i],p,Uhat[i]);
      }

      MVP(Uhat[j].data(),Uhat[j+1].data());

      gama=vDot(r0,Uhat[j+1]);
      alpha=pho0/gama;
      for(int i=0;i<=j;++i)
      {
        Multiply(Uhat[i+1],alpha,p);
        selfMinus(Rhat[i],p);
      }

      MVP(Rhat[j].data(),Rhat[j+1].data());

      Multiply(Uhat[0],alpha,p);
      selfPlus(sln,p);
    }   //j
    for(int j=1;j<=L;++j)
    {
      for(int i=1;i<=j-1;++i)
      {
        tao[i][j]=vDot(Rhat[i],Rhat[j])/sigma[i];
        Multiply(Rhat[i],tao[i][j],p);
        selfMinus(Rhat[j],p);
      }
      sigma[j]=vNorm(Rhat[j]);
      VgamaP[j]=vDot(Rhat[j],Rhat[0])/sigma[j];
    }
    Vgama[L]=VgamaP[L];
    omiga=Vgama[L];
    for(int j=L-1;j>=1;--j)
    {
      sum=0;
      for(int i=j+1;i<=L;++i)
        sum+=tao[j][i]*Vgama[i];
      Vgama[j]=VgamaP[j]-sum;
    }
    for(int j=1;j<=L-1;++j)
    {
      sum=0;
      for(int i=j+1;i<=L-1;i++)
        sum+=tao[j][i]*Vgama[i+1];
      VgamaPP[j]=Vgama[j+1]+sum;
    }
    Multiply(Rhat[0],Vgama[1],p);
    selfPlus(sln,p);
    Multiply(Rhat[L],VgamaP[L],p);
    selfMinus(Rhat[0],p);
    Multiply(Uhat[L],Vgama[L],p);
    selfMinus(Uhat[0],p);
    for(int j=1;j<=L-1;++j)
    {
      Multiply(Uhat[j],Vgama[j],p);
      selfMinus(Uhat[0],p);
      Multiply(Rhat[j],VgamaPP[j],p);
      selfPlus(sln,p);
      Multiply(Rhat[j],VgamaP[j],p);
      selfMinus(Rhat[0],p);
    }

    ++iterCnt;
    rAbs=vAbs(Rhat[0]);
    err=rAbs/rhsAbs;
    std::cout << "Iteration Count = " << iterCnt << ";\tRelative Error = " << err << std::endl;

    if( err < 0.001 ) // ITERATIVE_ERROR
      break;
  }
}

void solver_krylov::MVP(std::complex<double> *vIpt, std::complex<double> *vOpt)
{
  char transa = 'N'; // transpose matrix: 'T' or 'C'
  mkl_cspblas_zcsrgemv(&transa, &nv, (MKL_Complex16*)matA0, iA0, jA0, (MKL_Complex16*)vIpt, (MKL_Complex16*)vOpt);
}

/*
void solver_krylov::MVP(std::complex<double> *vIpt, std::complex<double> *vOpt)
{
  tempVec3.assign(nn,ZZERO);
  tempVec2.assign(nn,ZZERO);
  tempVec1.assign(nv,ZZERO);

  char transa = 'N'; // transpose matrix: 'T' or 'C'
  mkl_cspblas_zcsrgemv(&transa, &nn, (MKL_Complex16*)matA3, iA3, jA3, (MKL_Complex16*)vIpt, (MKL_Complex16*)tempVec3.data());

  s.solve(tempVec3.data(), tempVec2.data(), 1);

  mkl_cspblas_zcsrgemv(&transa, &nv, (MKL_Complex16*)matA1, iA1, jA1, (MKL_Complex16*)tempVec2.data(), (MKL_Complex16*)tempVec1.data());

  char uplo = 'U'; // upper triangle matrix
  mkl_cspblas_zcsrsymv(&uplo, &nv, (MKL_Complex16*)matA0, iA0, jA0, (MKL_Complex16 *)vIpt, (MKL_Complex16*)vOpt);

  for (int ii=0; ii<nv; ++ii) vOpt[ii] += tempVec1[ii];
}
*/

/*
void solver_krylov::init(const int n, const int m, const int LC_ON)
{
  this->LC_ON = LC_ON;

  icntl.resize(8);
  irc.resize(5);
  info.resize(3);
  cntl.resize(5);
  rinfo.resize(2);

  icntl[0] = 6;  // stdout for error message
  icntl[1] = 0;  // stdout for warnings
  icntl[2] = 31; // stdout for convergence history
  icntl[3] = 0;  // preconditioner location (1), 0 no , 1 left, 2 right, 3 double
  icntl[4] = 3;  // orthogonalization scheme 0 MGS, 1 IMGS, 2 CGS, 3 ICGS
  icntl[5] = 0;  // initial guess, use supplied initial guess, 0: x_0=0, 1, user supplied initital guess
  icntl[6] = 10000000; // Maximum number of iterations
  icntl[7] = 0;  // residual calculation strategy at restart
  // 0: use recurence formular at restart 1: default compute the true residual at each restart

  cntl[0] = 1e-3; // tol, 1e-3
  cntl[1] = 0; // scaling factor for normwise perturbation on A
  cntl[2] = 0; // scaling factor for normwise perturbation on b
  cntl[3] = 0; // scaling factor for normwise perturbation on the perconditioned matrix
  cntl[4] = 0; // scaling factor for normwise perturbation on the preconditioned right hand side

  if ( icntl[4] == 0 || icntl[4] == 1 ) {
    if ( icntl[7] == 1 ) lwork = m*m + m*(nloc+5) + 5*nloc+1;
    if ( icntl[7] == 0 ) lwork = m*m + m*(nloc+5) + 6*nloc+1;
  } else if ( icntl[4] == 2 || icntl[4] == 3 ) {
    if ( icntl[7] == 1 ) lwork = m*m + m*(nloc+5) + 5*nloc+m+2;
    if ( icntl[7] == 0 ) lwork = m*m + m*(nloc+5) + 6*nloc+m+2;
  }

  work.resize(lwork);  // maybe work do not need to set 0

  aux.resize(n);

  iteg =1;
  tran = 'C';
  ZERO = std::complex<double>(0.0e0, 0.0e0);
  ONE = std::complex<double>(1.0e0, 0.0e0);

  // copy input
  this->n = n;
  this->m = m;
  nmv = 0;
  corner_solution_time = 0.0;

  // reqs size:
  int reqs_size = 0;
  for (int i=ds.first; i<ds.second; ++i) {
    for(int j = 0; j<neibors[i].size(); ++j) {
      int nb = neibors[i][j];
      if (d2p[nb] != my_id) reqs_size += 2;
    }
  }
  reqs.resize(reqs_size);

  recvbuf.resize(num_domains);
  sendbuf.resize(num_domains);
  for (int i=0; i<num_domains; ++i) {
    int f_dof = f_dofs[i];
    recvbuf[i].resize(f_dof);
    sendbuf[i].resize(f_dof);
  }
}


void solver_krylov::solve(double *x, double *b)
{
  for(int i=0; i<nloc; ++i) work[nloc+i] = b[i];
  for (int jobDone = 0; jobDone==0; ) {
    int mm=m,nn = n;
    drive_zgmres_(&nn,&nloc,&mm,&lwork,work.data(),irc.data(),icntl.data(),cntl.data(),info.data(),rinfo.data());
    int colx=irc[1],coly=irc[2],colz=irc[3],nbscal = irc[4];
    switch ( irc[0] ) {
      case 1:  // perform the matrix vector product
        ++nmv;
        matvec(&work[colx-1],&work[colz-1]);
        break;
      case 2:  // perform the left preconditioning: work(colz) <-- M^{-1} * work(colx)
        printf("no left pre\n"); exit(1);
      case 3:  // perform the right preconditioning
        printf("no right pre\n"); exit(1);
      case 4:  // perform the scalar product: work(colz) <-- work(colx) work(coly)
        zgemv(&tran,&nloc,&nbscal,(MKL_Complex16*)&ONE,(MKL_Complex16*)&work[colx-1],&nloc,(MKL_Complex16*)&work[coly-1],
            &iteg,(MKL_Complex16*)&ZERO,(MKL_Complex16*)aux.data(),&iteg);
        MPI::COMM_WORLD.Allreduce(aux.data(),&work[colz-1],nbscal,MPI::DOUBLE_COMPLEX,MPI::SUM);
        break;
      default:
        jobDone = 1;
    }
  }
  for(int i=0; i<nloc; ++i) x[i] = work[i]; // final solution is here
}
*/


