
#ifndef __numeric__
#define __numeric__

#include <vector>
#include <complex>
#include <iostream>
#include <cmath>
#include <string>
#include <fstream>
#include "env_vars.h"


//sphankel1(long n,double x) is designed for
//calculating spherical hankel function of
//the 1st kind.

#define RTPIO2 1.2533141
#define EPS 1.0e-10
#define FPMIN 1.0e-30
#define MAXIT 10000
#define XMIN 2.0


void beschb(double x,double *gam1,double *gam2,double *gampl,double *gammi);
double chebev(double a,double b,double *c,long m,double x);


inline void nerror(char *error_txt)
{
  std::cout<<"\n Numerical Recipes run-time error...";
  std::cout<<"\n"<<error_txt;
  std::cout<<"\n...now exiting tosystem...";
  long key;
  std::cout<<"\ninput a number";
  std::cin>>key;
  std::exit(0);
}

inline long IMAX(const long &a,const long &b)
{
  if (a>b)
    return a;
  return b;
}

inline double SIGN(const double &a,const double &b)
{
  if (b>=0)
    return(fabs(a));
  return(-fabs(a));
}

void bessjy(double x,double xnu,double *rj,double *ry,double *rjp,double *ryp)
{
  long i,isign,l,nl;
  double a,b,br,bi,c,cr,ci,d,del,del1,den,di,dlr,dli,dr,e,f,fact,fact2,
         fact3,ff,gam,gam1,gam2,gammi,gampl,h,p,pimu,pimu2,q,r,rjl,
         rjl1,rjmu,rjp1,rjpl,rjtemp,ry1,rymu,rymup,rytemp,sum,sum1,
         temp,w,x2,xi,xi2,xmu,xmu2;

  if (x<=0.0||xnu<0.0)
    nerror("bad arguments in bessjy");
  nl=(x<XMIN)?long(xnu+0.5):IMAX(0,long(xnu-x+1.5));

  xmu=xnu-nl;
  xmu2=xmu*xmu;
  xi=1./x;
  xi2=2.*xi;
  w=xi2/M_PI;
  isign=1;
  h=xnu*xi;
  if (h<FPMIN)
    h=FPMIN;
  b=xi2*xnu;
  d=0.0;
  c=h;
  for (i=1;i<=MAXIT;i++)
  {
    b+=xi2;
    d=b-d;
    if (fabs(d)<FPMIN)
      d=FPMIN;
    c=b-1./c;
    if (fabs(c)<FPMIN)
      c=FPMIN;
    d=1.0/d;
    del=c*d;
    h=del*h;
    if (d<0.)
      isign=-isign;
    if (fabs(del-1.)<EPS)
      break;
  }
  if (i>MAXIT)
    nerror("x too large in bessjy;try asymptotic expansion");
  rjl=isign*FPMIN;
  rjpl=h*rjl;
  rjl1=rjl;
  rjp1=rjpl;
  fact=xnu*xi;
  for (l=nl;l>=1;l--)
  {
    rjtemp=fact*rjl+rjpl;
    fact-=xi;
    rjpl=fact*rjtemp-rjl;
    rjl=rjtemp;
  }
  if (rjl==0.)
    rjl=EPS;
  f=rjpl/rjl;
  if (x<XMIN)
  {
    x2=0.5*x;
    pimu=M_PI*xmu;
    fact=(fabs(pimu)<EPS?1.0:pimu/sin(pimu));
    d=-log(x2);
    e=xmu*d;
    fact2=(fabs(e)<EPS?1.0:sinh(e)/e);
    beschb(xmu,&gam1,&gam2,&gampl,&gammi);
    ff=2.0/M_PI*fact*(gam1*cosh(e)+gam2*fact2*d);
    e=exp(e);
    p=e/(gampl*M_PI);
    q=1./(e*M_PI*gammi);
    pimu2=0.5*pimu;
    fact3=(fabs(pimu2)<EPS?1.:sin(pimu2)/pimu2);
    r=M_PI*pimu2*fact3*fact3;
    c=1.0;
    d=-x2*x2;
    sum=ff+r*q;
    sum1=p;
    for (i=1;i<=MAXIT;i++)
    {
      ff=(i*ff+p+q)/(i*i-xmu2);
      c*=(d/i);
      p/=(i-xmu);
      q/=(i+xmu);
      del=c*(ff+r*q);
      sum+=del;
      del1=c*p-i*del;
      sum1+=del1;
      if (fabs(del)<(1.0+fabs(sum))*EPS)
        break;
    }
    if (i>MAXIT)
      nerror("bessy series failed to converge");
    rymu=-sum;
    ry1=-sum1*xi2;
    rymup=xmu*xi*rymu-ry1;
    rjmu=w/(rymup-f*rymu);
  }
  else
  {
    a=0.25-xmu2;
    p=-0.5*xi;
    q=1.0;
    br=2.*x;
    bi=2.;
    fact=a*xi/(p*p+q*q);
    cr=br+q*fact;
    ci=bi+p*fact;
    den=br*br+bi*bi;
    dr=br/den;
    di=-bi/den;
    dlr=cr*dr-ci*di;
    dli=cr*di+ci*dr;
    temp=p*dlr-q*dli;
    q=p*dli+q*dlr;
    p=temp;
    for (i=2;i<=MAXIT;i++)
    {
      a+=2*(i-1);
      bi+=2.0;
      dr=a*dr+br;
      di=a*di+bi;
      if (fabs(dr)+fabs(di)<FPMIN)
        dr=FPMIN;
      fact=a/(cr*cr+ci*ci);
      cr=br+cr*fact;
      ci=bi-ci*fact;
      if (fabs(cr)+fabs(ci)<FPMIN)
        cr=FPMIN;
      den=dr*dr+di*di;
      dr/=den;
      di/=-den;
      dlr=cr*dr-ci*di;
      dli=cr*di+ci*dr;
      temp=p*dlr-q*dli;
      q=p*dli+q*dlr;
      p=temp;
      if (fabs(dlr-1.)+fabs(dli)<EPS)

        break;
    }
    if (i>MAXIT)
      nerror("cf2 failed in bessjy");
    gam=(p-f)/q;
    rjmu=sqrt(w/((p-f)*gam+q));
    rjmu=SIGN(rjmu,rjl);
    rymu=rjmu*gam;
    rymup=rymu*(p+q/gam);
    ry1=xmu*xi*rymu-rymup;
  }
  fact=rjmu/rjl;
  *rj=rjl1*fact;
  *rjp=rjp1*fact;
  for (i=1;i<=nl;i++)
  {
    rytemp=(xmu+i)*xi2*ry1-rymu;
    rymu=ry1;
    ry1=rytemp;
  }
  *ry=rymu;
  *ryp=xnu*xi*rymu-ry1;
}

#define NUSE1 5
#define NUSE2 5
void beschb(double x,double *gam1,double *gam2,double *gampl,double *gammi)
{
  double xx;
  static double c1[]={-1.142022680371172e0,6.516511267076e-3,
                       3.08709017308e-4,-3.470626964e-6,6.943764e-9,
                      3.6780e-11,-1.36e-13};
  static double c2[]={1.843740587300906e0,-0.076852840844786e0,
                       1.271927136655e-3,-4.971736704e-6,-3.3126120e-8,
                      2.42310e-10,-1.70e-13,-1.0e-15};
  xx=8.*x*x-1.;
  *gam1=chebev(-1.0,1.0,c1,NUSE1,xx);
  *gam2=chebev(-1.0,1.0,c2,NUSE2,xx);
  *gampl=*gam2-x*(*gam1);
  *gammi=*gam2+x*(*gam1);
}

double chebev(double a,double b,double *c,long m,double x)
{
  double d=0.0,dd=0.0,sv,y,y2;
  long j;
  if ((x-a)*(x-b)>0)
    nerror("x not in range in routine chebev");
  y2=2.*(y=(2.*x-a-b)/(b-a));
  for (j=m-1;j>=1;j--)
  {
    sv=d;
    d=y2*d-dd+c[j];
    dd=sv;
  }
  return y*d-dd+0.5*c[0];
}


std::complex<double> sphankel1(long n,double x)
{
  double factor,order,rj,ry,rjp,ryp;
  if (n<0||x<=0.0)
    nerror("bad argument in sphankel1");
  order=n+0.5;
  bessjy(x,order,&rj,&ry,&rjp,&ryp);
  factor=RTPIO2/sqrt(x);
  std::complex<double> hankel1=std::complex<double>(factor*rj,factor*ry);
  return(hankel1);
}

double spbessl1(long n,double x)
{
  double factor,order,rj,ry,rjp,ryp;
  if (n<0||x<=0.0)
    nerror("bad argument in sphankel1");
  order=n+0.5;
  bessjy(x,order,&rj,&ry,&rjp,&ryp);
  factor=RTPIO2/sqrt(x);
  return(factor*rj);
}

//Legend(long n,double x) is designed
//for calculating legend polyomial of n orders.
double Legend(long n,double x)
{
  double Legi,Legi_1,Legi_2;
  long i;
  if (n==0)
    return(1);
  else if (n==1)
    return(x);
  Legi_2=1;
  Legi_1=x;
  for (i=2;i<n;i++)
  {
    Legi=(2*i-1)*x*Legi_1/i-(i-1)*Legi_2/i;
    Legi_2=Legi_1;
    Legi_1=Legi;
  }
  Legi=(2*n-1)*x*Legi_1/n-(n-1)*Legi_2/n;
  return(Legi);
}

double Legend(long n,double x,double Pn_1,double Pn_2)
{
  double Pn;

  if (n==0)
    return(1);
  else if (n==1)
    return(x);
  else
    Pn=(2*n-1)*x*Pn_1/n-(n-1)*Pn_2/n;
  return(Pn);
}


std::complex<double> hankel1(long n,std::complex<double> x,std::complex<double> hn_1,std::complex<double> hn_2)
{
  std::complex<double> hn;
  std::complex<double> J(0,1);
  if(n==0)
    return exp(J*x)/(J*x);
  else if (n==1)
    return -(std::complex<double>(1)+J/x)*exp(J*x)/x;
  else
    hn=std::complex<double>((2*n-1))*hn_1/x-hn_2;
  return hn;
}

////////////////////////////////////////////////////////////////////////////////
///OTHER FUNCTIONS//////////////////////////////////////////////////////////////
inline double sign(double D)
{
  if (D>0.0)       return (1.0);
  else if (D<0.0)  return (-1.0);
  else             return (0.0);
}



std::complex<double> i_l(long l)
{
  long n=l%4;
  switch(n)
  {
    case 0:return(1.0);
    case 1:return(ZJ);
    case 2:return(-1.0);
    case 3:return(-ZJ);
  }
  return 0;
}

//inline long round(double num)
//{
//  long a=long(num);
//  double b=fabs(num-a);
//  if (num>0.0)
//  {
//    if (b>=0.5)
//    {
//      return a+1;
//    }
//    else
//    {
//      return a;
//    }
//  }
//  else if (num<0.0)
//  {
//    if (b>=0.5)
//    {
//      return a-1;
//    }
//    else
//    {
//      return a;
//    }
//  }
//  else
//  {
//    return 0;
//  }
//}

void Minus(std::vector<std::complex<double> >& vect1,std::vector<std::complex<double> >& vect2,
           std::vector<std::complex<double> >& rhs)
{
  long nn=vect1.size();
  for (long n=0;n<nn;n++)
  {
    rhs[n]=vect1[n]-vect2[n];
  }
}

void Divide(std::vector<std::complex<double> >& vect,double c,std::vector<std::complex<double> >& rhs)
{
  long nn=vect.size();
  for (long n=0;n<nn;n++)
  {
    rhs[n]=vect[n]/c;
  }
}

void Multiply(std::vector<std::complex<double> >& vect,double c,std::vector<std::complex<double> >& rhs)
{
  long nn=vect.size();
  for (long n=0;n<nn;n++)
  {
    rhs[n]=vect[n]*c;
  }
}

void Multiply(std::vector<std::complex<double> >& vect,std::complex<double> c,std::vector<std::complex<double> >& rhs)
{
  long nn=vect.size();
  for (long n=0;n<nn;n++)
  {
    rhs[n]=vect[n]*c;
  }
}

void selfPlus(std::vector<std::complex<double> >& vect1,std::vector<std::complex<double> >& vect2)
{
  long nn=vect1.size();
  for (long n=0;n<nn;n++)
  {
    vect1[n]+=vect2[n];
  }
}

void selfMinus(std::vector<std::complex<double> >& vect1,std::vector<std::complex<double> >& vect2)
{
  long nn=vect1.size();
  for (long n=0;n<nn;n++)
  {
    vect1[n]-=vect2[n];
  }
}


double vNorm(std::vector<std::complex<double> >& vect)
{
  long nn=vect.size();
  double rhs=0.0;
  for (long n=0;n<nn;++n)
  {
    rhs+=norm(vect[n]);
  }
  return rhs;
}

double vAbs(std::vector<std::complex<double> >& vect)
{
  double result;
  result=vNorm(vect);
  result=sqrt(result);
  return result;
}

std::complex<double> vDot(std::vector<std::complex<double> >& vect1,std::vector<std::complex<double> >& vect2)
{
  long nn=vect1.size();
  std::complex<double> rhs=0.0;
  for (long n=0;n<nn;++n)
  {
    rhs+=conj(vect1[n])*vect2[n];
  }
  return rhs;
}

//==============================================================================
//==============================================================================
bool InverseMatrix ( const std::complex<double> *matrix, std::complex<double> *inverse, long n )
{
  //refer to<<compute common algrithm ,Author Xu ShiLiang,p125>>

  long * IS, *JS;
  IS = new long[ n ];
  JS = new long[ n ];
  bool ret = false;
  long k;
  long i, j;
  for ( i = 0; i < n; i++ )
  {
    for ( j = 0; j < n; j++ )
    {
      inverse[ i * n + j ] = matrix[ i * n + j ];
#ifdef _DEBUG_

      if ( j == 0 && i == 0 )
        cout << "matrix " << endl;
      cout << matrix[ i * n + j ] << "\t";
      if ( j == n - 1 )
        cout << endl;
#endif

    }
  }
  for ( k = 0; k < n; k++ )
  {
    std::complex<double> fmax = inverse[ k * n + k ];
    IS[ k ] = k;
    JS[ k ] = k;
    for ( i = k; i < n; i++ )
    {
      for ( j = k; j < n; j++ )
      {
        if ( abs ( inverse[ i * n + j ] ) > abs ( fmax ) )
        {
          fmax = inverse[ i * n + j ];
          IS[ k ] = i;
          JS[ k ] = j;
        }
      }
    }

    if ( abs ( fmax ) == 0 )
      goto bailout;
    if ( IS[ k ] != k )           //row exchange
      for ( j = 0; j < n; j++ )
        std::swap ( inverse[ k * n + j ],
                    inverse[ IS[ k ] * n + j ] );
    if ( JS[ k ] != k )           //col exchange
      for ( i = 0; i < n; i++ )
        std::swap ( inverse[ i * n + k ],
                    inverse[ i * n + JS[ k ] ] );

    inverse[ k * n + k ] = double(1.0) / inverse[ k * n + k ];
    for ( j = 0; j < n; j++ )
      if ( j != k )
        inverse[ k * n + j ] =
          inverse[ k * n + j ] * inverse[ k * n +
                                          k ];
    for ( i = 0; i < n; i++ )
    {
      if ( i != k )
      {
        for ( j = 0; j < n; j++ )
          if ( j != k )
            inverse[ i * n + j ] =
              inverse[ i * n + j ] -
              inverse[ i * n +
                       k ] *
              inverse[ k * n + j ];
      }
    }
    for ( i = 0; i < n; i++ )
      if ( i != k )
        inverse[ i * n + k ] =
          -inverse[ i * n + k ] * inverse[ k * n +
                                           k ];
  }

  for ( k = n - 1; k >= 0; k-- )
  {
    for ( j = 0; j < n; j++ )
      if ( JS[ k ] != k )
        std::swap ( inverse[ k * n + j ],
                    inverse[ JS[ k ] * n + j ] );
    for ( i = 0; i < n; i++ )
      if ( IS[ k ] != k )
        std::swap ( inverse[ i * n + k ],
                    inverse[ i * n + IS[ k ] ] );
    if ( k == 0 )
      break;
  }
  ret = true;
bailout:
  delete [] IS;
  delete [] JS;
  return ret;
}
//==============================================================================
//==============================================================================



#endif


