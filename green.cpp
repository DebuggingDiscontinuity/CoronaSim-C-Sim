#include "green.h"
#include "env_vars.h"
#include "tinymat.h"
#include "subs.h"

struct doublecomplex {
  double re;
  double im;
};

extern "C" void zbesh_(double *zr,  double *zi,  double *fnu, long *kode, long *m, long *n,
                       double *cyr, double *cyi, long *nz, long *ierr);
extern "C" void zbesj_(double *zr,  double *zi,  double *fnu, long *kode, long *n,
                       double *cyr, double *cyi, long *nz, long *ierr);

extern "C" void cjyna_(long *n,doublecomplex *z,long *nm,doublecomplex *cbj,doublecomplex *cdj,doublecomplex *cby,doublecomplex *cdy);
extern "C" void cjynb_(long *n,doublecomplex *z,long *nm,doublecomplex *cbj,doublecomplex *cdj,doublecomplex *cby,doublecomplex *cdy);


void cart2polar(nym::Vector<double,2> xy, nym::Vector<double,2> &rp)
{
  double x=xy[0], y=xy[1];
  double rho=std::sqrt(x*x+y*y);
  //double phi=std::atan(y/x);
  //if      (x<0.0) phi+=M_PI;    // x<0.0, y> or <0.0
  //else if (y<0.0) phi+=2*M_PI;  // x>0.0, y<0.0
  double phi=std::atan2(y,x);
  if (phi<0.0) phi+=2*M_PI;
  rp[0]=rho,rp[1]=phi;
}
std::complex<double> j_nl(long l) // j^{-l}
{
  long n=l%4;
  switch(n)
  {
    case 0:return(1.0);
    case 1:return(-ZJ);
    case 2:return(-1.0);
    case 3:return(ZJ);
  }
  return 0;
}

inline double J0(double x) {
  double fnu = 0.0;
  long n = 1, kode = 1;
  double cyr=0.0, cyi=0.0;
  long nz=0, ierr=0;
  double xr=x, xi=0.0;
  zbesj_(&xr, &xi, &fnu, &kode, &n, &cyr, &cyi, &nz, &ierr);
  return cyr;
}

inline double J1(double x) {
  double fnu = 1.0;
  long n = 1, kode = 1;
  double cyr=0.0, cyi=0.0;
  long nz=0, ierr=0;
  double xr=x, xi=0.0;
  zbesj_(&xr, &xi, &fnu, &kode, &n, &cyr, &cyi, &nz, &ierr);
  return cyr;
}

// sqrt: branch cut along positive real axis (pr)
std::complex<double> sqrt_pr(std::complex<double> arg)
{
  nym::Vector<double,2> xy, rp;
  xy = real(arg), imag(arg);
  cart2polar(xy, rp);

  rp[0] = std::sqrt(rp[0]);
  rp[1] = rp[1]/2.0;

  return std::complex<double>(rp[0]*std::cos(rp[1]), rp[0]*std::sin(rp[1]));
}


double kernel_func(int nu, nym::Vector<double,3> rFld, nym::Vector<double,3> rSrc, double k)
{
  //double  fnu  = 1; // initial order of Bessel function
  double  fnu  = double(nu);
  long     n   = 1; // number of orders to be calculated
  long    kode = 1; // non-scaled Bessel function
  double cyr, cyi;
  long    nz, ierr;

  nym::Vector<double,3> r = rFld - rSrc;
  double rn = sqrt(r(0)*r(0)+r(1)*r(1)+r(2)*r(2));
  double kr = rn*k;
  double ki = 0.0;

  zbesj_(&kr, &ki, &fnu, &kode, &n, &cyr, &cyi, &nz, &ierr);

  double green = k * cyr / (2.0*M_PI);
  if (nu == 1) green /= rn;

  return green;
}

double kernel_func(double k, double r, double R)
{
  double  fnu;
  long     n   = 1; // number of orders to be calculated
  long    kode = 1; // non-scaled Bessel function
  double cyr0, cyi0;
  double cyr1, cyi1;
  long    nz, ierr;

  double kr;
  double ki = 0.0;

  fnu = 0; kr = r*k;
  zbesj_(&kr, &ki, &fnu, &kode, &n, &cyr0, &cyi0, &nz, &ierr);

  fnu = 1; kr = R*k;
  zbesj_(&kr, &ki, &fnu, &kode, &n, &cyr1, &cyi1, &nz, &ierr);

  double green = R * cyr0 * cyr1;

  return green;
}

std::complex<double> kernel_func_phi(nym::Vector<double,3> rFld, nym::Vector<double,3> rSrc, double K, double phi)
{
  nym::Vector<double,3> R = rFld - rSrc;
  // Here we assume the mask is in the xy plane
  nym::Vector<double,3> k; k = std::cos(phi), std::sin(phi), 0.0;
  double A  = dot(k,R);
  double KA = K*A;

  std::complex<double> green;

  if (std::abs(KA) < 1E-4) green = 0.5 + ZJ*KA/3.0 - KA*KA/8.0 - ZJ*KA*KA*KA/30.0 + KA*KA*KA*KA/144.0;
  else                     green = ( (1.0-ZJ*KA) * std::exp(ZJ*KA) - 1.0 ) / (KA*KA);

  green = green * K*K / (4.0*M_PI*M_PI);

  return green;
}

void Test_Bessel()
{
  //double  fnu  = 1; // initial order of Bessel function
  double  fnu  = double(1);
  long     n   = 1; // number of orders to be calculated
  long    kode = 1; // non-scaled Bessel function
  double cyr, cyi;
  long    nz, ierr;

  double kr;
  double ki = 0.0;

  std::cout<<std::endl;
  for (int ii = -16; ii <= 0; ++ii) {
    kr = pow(10,ii);
    zbesj_(&kr, &ki, &fnu, &kode, &n, &cyr, &cyi, &nz, &ierr);
    std::cout<<"\t"<<ii<<"\t"<<cyr/kr<<std::endl;
  }
  std::cout<<std::endl;

  exit(0);
}

void delta_field_free_space(long TM_TE, nym::Vector<double,2> rFld, nym::Vector<double,2> rSrc,
                            std::complex<double> k, std::complex<double> eta,
                            nym::Vector<std::complex<double>,3> &efield,
                            nym::Vector<std::complex<double>,3> &hfield)
{
  double zr, zi, fnu=0;
  long kode=1, m=2, n=2;
  double cyr[2], cyi[2];
  long nz, ierr;

  nym::Vector<double,2> r = rFld - rSrc, polar;
  cart2polar(r,polar);

  std::complex<double> krho = k*polar[0];
  zr = krho.real();
  zi = krho.imag();

  zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr, cyi, &nz, &ierr);

  std::complex<double> e,h;
  if (TM_TE == 0) { // TM: Ez, Jz
    //efield = std::complex<double>(cyr,cyi) / (4.0*ZJ); efield *= -ZJ*k*eta;
    e = - k*eta* std::complex<double>(cyr[0],cyi[0]) / 4.0;
    h =   k*     std::complex<double>(cyr[1],cyi[1]) / (4.0*ZJ);
    efield = 0.0,0.0,e;
    hfield = -h*std::sin(polar[1]),h*std::cos(polar[1]),0.0;
  }
  else { // TE: Hz, Jt
    h = - k/eta* std::complex<double>(cyr[0],cyi[0]) / 4.0;
    e = - k*     std::complex<double>(cyr[1],cyi[1]) / (4.0*ZJ);
    hfield = 0.0,0.0,h;
    efield = -e*std::sin(polar[1]),e*std::cos(polar[1]),0.0;
  }
}

void green_func_free_space(nym::Vector<double,2> rFld, nym::Vector<double,2> rSrc,
                           std::complex<double> k, std::complex<double> &green)
{
  double zr, zi, fnu=0;
  long kode=1, m=2, n=1;
  double cyr, cyi;
  long nz, ierr;

  nym::Vector<double,2> r = rFld - rSrc;
  std::complex<double> krho = sqrt(r(0)*r(0)+r(1)*r(1))*k;
  zr = krho.real();
  zi = krho.imag();

  zbesh_(&zr, &zi, &fnu, &kode, &m, &n, &cyr, &cyi, &nz, &ierr);
  green = std::complex<double>(cyr,cyi) / (4.0*ZJ);
}


// This function uses Dr. Jin's package. It works, but is slower than the other package.
/*
void green_func_free_space(nym::Vector<double,2> rFld, nym::Vector<double,2> rSrc,
                           std::complex<double> k, std::complex<double> &green)
{
  long n=0, nm;
  std::vector<doublecomplex> cbj,cdj,cby,cdy;
  cbj.resize(n+1);cdj.resize(n+1);cby.resize(n+1);cdy.resize(n+1);
  std::complex<double> j,y;

  nym::Vector<double,2> r = rFld - rSrc;
  std::complex<double> krho = sqrt(r(0)*r(0)+r(1)*r(1))*k;
  doublecomplex z; z.re=krho.real();z.im=krho.imag();

  cjynb_(&n,&z,&nm,cbj.data(),cdj.data(),cby.data(),cdy.data());
  j=std::complex<double>(cbj[0].re,cbj[0].im);
  y=std::complex<double>(cby[0].re,cby[0].im);
  green = (j-ZJ*y) / (4.0*ZJ);
}
*/


void green_func_free_space(nym::Vector<double,2> rFld, nym::Vector<double,2> rSrc,
                           std::complex<double> k, std::complex<double> &green,
                           nym::Vector<std::complex<double>,3> &delGreen)
{
  double zr, zi, fnu=0;
  long kode=1, m=2, n=2; // n: highest order
  std::vector<double> cyr, cyi;
  cyr.resize(n); cyi.resize(n);
  long nz, ierr;

  nym::Vector<double,2> r = rFld - rSrc;
  double rho = sqrt(r(0)*r(0)+r(1)*r(1));
  zr = rho*k.real();
  zi = rho*k.imag();

  zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr.data(), cyi.data(), &nz, &ierr);
  green = std::complex<double>(cyr[0],cyi[0]) / (4.0*ZJ);

  std::complex<double> temp = - std::complex<double>(cyr[1],cyi[1]) * k / (4.0*ZJ*rho);
  delGreen = temp*r(0), temp*r(1), 0.0;
}


// E^inc (uniary) and H^inc, direction: out of origin, ATTENTION
// alpha: 0: E_pol = hat_phi; M_PI/2.0: E_pol = hat_theta
void plane_wave_point_eval(const double alpha, const std::complex<double> k0, const std::complex<double> eta_r,
                           double theta_dir, double phi_dir, long toward_origin, nym::Vector<double, 3> & xyz,
                           nym::Vector<std::complex<double>, 3> & efield, nym::Vector<std::complex<double>, 3> &hfield)
{
  nym::Vector<double, 3> hat_theta, hat_phi, unit_k0_vec;
  nym::Vector<std::complex<double>, 3 > k0_vec;
  unit_vectors_sph(theta_dir, phi_dir, hat_theta, hat_phi, unit_k0_vec);
  if (toward_origin == 1) unit_k0_vec = -unit_k0_vec;
  k0_vec = k0*unit_k0_vec;
  efield = (sin(alpha)*hat_theta + cos(alpha)*hat_phi)*exp(-ZJ*dot(k0_vec, xyz));
  hfield = cross(unit_k0_vec, efield) / (eta0*eta_r);
}


void lossy_insersion::init(long terms, long ex_in_equiv, double rhoIpt, double phi_i,
                           std::complex<double> eps_in, std::complex<double> mu_in,
                           std::complex<double> eps_ex, std::complex<double> mu_ex,
                           double omegaMu0, double k0, long tmteIpt)
{
  TM_TE = tmteIpt;
  Ex_In_Equiv = ex_in_equiv; // 0: insert in; 1: insert out
  phi_inc = phi_i;

  center = 0.0,0.0;
  radius_a = rhoIpt;

  //sqr_ep=sqrt_pr(eps_in/eps_ex);
  //sqr_mu=sqrt_pr(mu_in/mu_ex);
  //eta   = sqrt_pr(mu_ex/eps_ex)*eta0;
  //etad  = sqrt_pr(mu_in/eps_in)*eta0;
  //k     = k0*sqrt_pr(eps_ex*mu_ex);
  //kd    = k0*sqrt_pr(eps_in*mu_in);

  sqr_ep = sqrt_pr(eps_in)/sqrt_pr(eps_ex);
  sqr_mu = sqrt_pr(mu_in)/sqrt_pr(mu_ex);
  eta    = sqrt_pr(mu_ex)/sqrt_pr(eps_ex)*eta0;
  etad   = sqrt_pr(mu_in)/sqrt_pr(eps_in)*eta0;
  k      = k0*sqrt_pr(eps_ex)*sqrt_pr(mu_ex);
  kd     = k0*sqrt_pr(eps_in)*sqrt_pr(mu_in);

  ka     = k*radius_a;
  kda    = kd*radius_a;

  wMu    = omegaMu0 * mu_ex;  // k0 * eta0 = omega * mu
  wMud   = omegaMu0 * mu_in;  // kd * etad = omega * mu_d

  expan_term = terms; // number of terms in the wave expansion: 0 ~ terms
  a_n.assign(expan_term+1,0);
  c_n.assign(expan_term+1,0);

  std::vector<std::complex<double> > J_ka, J_kda, H_ka, H_kda;
  std::vector<std::complex<double> > Jp_ka, Jp_kda, Hp_ka, Hp_kda;

  J_ka.assign(expan_term+2,0);
  Jp_ka.assign(expan_term+2,0);
  J_kda.assign(expan_term+2,0);
  Jp_kda.assign(expan_term+2,0);
  H_ka.assign(expan_term+2,0);
  Hp_ka.assign(expan_term+2,0);
  H_kda.assign(expan_term+2,0);
  Hp_kda.assign(expan_term+2,0);

  double zr, zi, fnu=0;
  long kode=1, m=2, n=expan_term+2; // n: highest order
  std::vector<double> cyr, cyi;
  long nz, ierr;

  zr = ka.real(); zi = ka.imag();

  cyr.assign(n,0); cyi.assign(n,0);
  zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr.data(), cyi.data(), &nz, &ierr);
  for (long i=0; i<n; ++i) H_ka[i] = std::complex<double>(cyr[i],cyi[i]);
  Hp_ka[0] = - H_ka[1];
  for (long i=1; i<n-1; ++i) Hp_ka[i] = 0.5*(H_ka[i-1]-H_ka[i+1]);

  cyr.assign(n,0); cyi.assign(n,0);
  zbesj_(&zr, &zi, &fnu, &kode, &n, cyr.data(), cyi.data(), &nz, &ierr);
  for (long i=0; i<n; ++i) J_ka[i] = std::complex<double>(cyr[i],cyi[i]);
  Jp_ka[0] = - J_ka[1];
  for (long i=1; i<n-1; ++i) Jp_ka[i] = 0.5*(J_ka[i-1]-J_ka[i+1]);

  zr = kda.real(); zi = kda.imag();

  cyr.assign(n,0); cyi.assign(n,0);
  zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr.data(), cyi.data(), &nz, &ierr);
  for (long i=0; i<n; ++i) H_kda[i] = std::complex<double>(cyr[i],cyi[i]);
  Hp_kda[0] = - H_kda[1];
  for (long i=1; i<n-1; ++i) Hp_kda[i] = 0.5*(H_kda[i-1]-H_kda[i+1]);

  cyr.assign(n,0); cyi.assign(n,0);
  zbesj_(&zr, &zi, &fnu, &kode, &n, cyr.data(), cyi.data(), &nz, &ierr);
  for (long i=0; i<n; ++i) J_kda[i] = std::complex<double>(cyr[i],cyi[i]);
  Jp_kda[0] = - J_kda[1];
  for (long i=1; i<n-1; ++i) Jp_kda[i] = 0.5*(J_kda[i-1]-J_kda[i+1]);

  std::complex<double> deno,numr; //,j_n;

  if (Ex_In_Equiv == 0) { // insert in
    if (TM_TE == 0) { // TM: Ez, Jz
      for (long i=0; i<=expan_term; ++i) {
        ////j_n  = std::exp(-ZJ*double{i}*M_PI/2.0); // j^{-i}
        //j_n = j_nl(i);

        numr = sqr_mu*Jp_ka[i]*J_kda[i]-sqr_ep*J_ka[i]*Jp_kda[i];
        deno = sqr_mu*Hp_ka[i]*J_kda[i]-sqr_ep*H_ka[i]*Jp_kda[i];

        // For dielectric cylinder
        a_n[i] = numr/deno;
        c_n[i] = 2.0*sqr_mu/deno;

        // For incident plane wave
        //a_n[i] = j_n;
        //c_n[i] = j_n;

        // For PEC cylinder
        ////a_n[i] = -j_n*J_ka[i]/H_ka[i];
        //a_n[i] = J_ka[i]/H_ka[i];
        //c_n[i] = 0.0;
      }
    }
    else {            // TE: Hz, Jt
      for (long i=0; i<=expan_term; ++i) {
        ////j_n  = std::exp(-ZJ*double{i}*M_PI/2.0); // j^{-i}
        //j_n = j_nl(i);
        deno = sqr_ep*Hp_ka[i]*J_kda[i]-sqr_mu*H_ka[i]*Jp_kda[i];
        numr = sqr_ep*Jp_ka[i]*J_kda[i]-sqr_mu*J_ka[i]*Jp_kda[i];

        // For dielectric cylinder
        //a_n[i] = -j_n*numr/deno;
        //c_n[i] = j_n*2.0*sqr_mu/(ZJ*M_PI*ka*deno);
        a_n[i] = numr/deno;
        c_n[i] = 2.0*sqr_ep/deno;

        // For incident plane wave
        ////a_n[i] = j_n;
        ////c_n[i] = j_n;
        //a_n[i] = 1.0;
        //c_n[i] = 1.0;

        // For PEC cylinder
        ////a_n[i] = -j_n*Jp_ka[i]/Hp_ka[i];
        //a_n[i] = Jp_ka[i]/Hp_ka[i];
        //c_n[i] = 0.0;
      }
    }
  }
  else {                  // insert out
    if (TM_TE == 0) { // TM: Ez, Jz
      for (long i=0; i<=expan_term; ++i) {
        ////j_n  = std::exp(-ZJ*double{i}*M_PI/2.0); // j^{-i}
        //j_n = j_nl(i);

        numr = sqr_mu*Hp_ka[i]*H_kda[i]-sqr_ep*H_ka[i]*Hp_kda[i];
        deno = sqr_mu*Hp_ka[i]*J_kda[i]-sqr_ep*H_ka[i]*Jp_kda[i];

        // For dielectric cylinder
        a_n[i] = numr/deno;
        c_n[i] = 2.0*sqr_ep/deno;

        //std::cout<<"\n\tnumr = "<<numr<<"\tdeno = "<<deno;
        //std::cout<<"\n\ta_n["<<i<<"] = "<<a_n[i];
        //std::cout<<"\n\tc_n["<<i<<"] = "<<c_n[i]<<"\n";

        // For incident plane wave
        //a_n[i] = j_n;
        //c_n[i] = j_n;

        // For PEC cylinder
        ////a_n[i] = -j_n*J_ka[i]/H_ka[i];
        //a_n[i] = J_ka[i]/H_ka[i];
        //c_n[i] = 0.0;
      }
    }
    else {            // TE: Hz, Jt
      for (long i=0; i<=expan_term; ++i) {
        /*
        ////j_n  = std::exp(-ZJ*double{i}*M_PI/2.0); // j^{-i}
        //j_n = j_nl(i);
        deno = sqr_ep*Hp_ka[i]*J_kda[i]-sqr_mu*H_ka[i]*Jp_kda[i];
        numr = sqr_ep*Jp_ka[i]*J_kda[i]-sqr_mu*J_ka[i]*Jp_kda[i];

        // For dielectric cylinder
        //a_n[i] = -j_n*numr/deno;
        //c_n[i] = j_n*2.0*sqr_mu/(ZJ*M_PI*ka*deno);
        a_n[i] = numr/deno;
        c_n[i] = 2.0*sqr_ep/deno;

        // For incident plane wave
        ////a_n[i] = j_n;
        ////c_n[i] = j_n;
        //a_n[i] = 1.0;
        //c_n[i] = 1.0;

        // For PEC cylinder
        ////a_n[i] = -j_n*Jp_ka[i]/Hp_ka[i];
        //a_n[i] = Jp_ka[i]/Hp_ka[i];
        //c_n[i] = 0.0;
        */
      }
    }
  }
}

void lossy_insersion::init(long terms, long ex_in_equiv, double rhoInt, double rhoExt, double phi_i,
                           std::complex<double> eps_in, std::complex<double> mu_in,
                           std::complex<double> eps_ex, std::complex<double> mu_ex,
                           double omegaMu0, double k0, long tmteIpt)
{
  TM_TE = tmteIpt;
  Ex_In_Equiv = ex_in_equiv; // 0: insert in; 1: insert out
  phi_inc = phi_i;

  radius_a = rhoInt;
  if (Ex_In_Equiv == 0) { // insert in
    center = 0.0,0.0;
  }
  else {                  // insert out
    center = - rhoInt - rhoExt, 0.0;
  }

  //sqr_ep=sqrt_pr(eps_in/eps_ex);
  //sqr_mu=sqrt_pr(mu_in/mu_ex);
  //eta   = sqrt_pr(mu_ex/eps_ex)*eta0;
  //etad  = sqrt_pr(mu_in/eps_in)*eta0;
  //k     = k0*sqrt_pr(eps_ex*mu_ex);
  //kd    = k0*sqrt_pr(eps_in*mu_in);

  sqr_ep = sqrt_pr(eps_in)/sqrt_pr(eps_ex);
  sqr_mu = sqrt_pr(mu_in)/sqrt_pr(mu_ex);
  eta    = sqrt_pr(mu_ex)/sqrt_pr(eps_ex)*eta0;
  etad   = sqrt_pr(mu_in)/sqrt_pr(eps_in)*eta0;
  k      = k0*sqrt_pr(eps_ex)*sqrt_pr(mu_ex);
  kd     = k0*sqrt_pr(eps_in)*sqrt_pr(mu_in);

  ka     = k*radius_a;
  kda    = kd*radius_a;

  wMu    = omegaMu0 * mu_ex;  // k0 * eta0 = omega * mu
  wMud   = omegaMu0 * mu_in;  // kd * etad = omega * mu_d

  expan_term = terms; // number of terms in the wave expansion: 0 ~ terms
  a_n.assign(expan_term+1,0);
  c_n.assign(expan_term+1,0);

  std::vector<std::complex<double> > J_ka, J_kda, H_ka, H_kda;
  std::vector<std::complex<double> > Jp_ka, Jp_kda, Hp_ka, Hp_kda;

  J_ka.assign(expan_term+2,0);
  Jp_ka.assign(expan_term+2,0);
  J_kda.assign(expan_term+2,0);
  Jp_kda.assign(expan_term+2,0);
  H_ka.assign(expan_term+2,0);
  Hp_ka.assign(expan_term+2,0);
  H_kda.assign(expan_term+2,0);
  Hp_kda.assign(expan_term+2,0);

  double zr, zi, fnu=0;
  long kode=1, m=2, n=expan_term+2; // n: highest order
  std::vector<double> cyr, cyi;
  long nz, ierr;

  zr = ka.real(); zi = ka.imag();

  cyr.assign(n,0); cyi.assign(n,0);
  zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr.data(), cyi.data(), &nz, &ierr);
  for (long i=0; i<n; ++i) H_ka[i] = std::complex<double>(cyr[i],cyi[i]);
  Hp_ka[0] = - H_ka[1];
  for (long i=1; i<n-1; ++i) Hp_ka[i] = 0.5*(H_ka[i-1]-H_ka[i+1]);

  cyr.assign(n,0); cyi.assign(n,0);
  zbesj_(&zr, &zi, &fnu, &kode, &n, cyr.data(), cyi.data(), &nz, &ierr);
  for (long i=0; i<n; ++i) J_ka[i] = std::complex<double>(cyr[i],cyi[i]);
  Jp_ka[0] = - J_ka[1];
  for (long i=1; i<n-1; ++i) Jp_ka[i] = 0.5*(J_ka[i-1]-J_ka[i+1]);

  zr = kda.real(); zi = kda.imag();

  cyr.assign(n,0); cyi.assign(n,0);
  zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr.data(), cyi.data(), &nz, &ierr);
  for (long i=0; i<n; ++i) H_kda[i] = std::complex<double>(cyr[i],cyi[i]);
  Hp_kda[0] = - H_kda[1];
  for (long i=1; i<n-1; ++i) Hp_kda[i] = 0.5*(H_kda[i-1]-H_kda[i+1]);

  cyr.assign(n,0); cyi.assign(n,0);
  zbesj_(&zr, &zi, &fnu, &kode, &n, cyr.data(), cyi.data(), &nz, &ierr);
  for (long i=0; i<n; ++i) J_kda[i] = std::complex<double>(cyr[i],cyi[i]);
  Jp_kda[0] = - J_kda[1];
  for (long i=1; i<n-1; ++i) Jp_kda[i] = 0.5*(J_kda[i-1]-J_kda[i+1]);

  std::complex<double> deno,numr; //,j_n;

  if (TM_TE == 0) { // TM: Ez, Jz
    for (long i=0; i<=expan_term; ++i) {
      ////j_n  = std::exp(-ZJ*double{i}*M_PI/2.0); // j^{-i}
      //j_n = j_nl(i);

      numr = sqr_mu*Jp_ka[i]*J_kda[i]-sqr_ep*J_ka[i]*Jp_kda[i];
      deno = sqr_mu*Hp_ka[i]*J_kda[i]-sqr_ep*H_ka[i]*Jp_kda[i];

      // For dielectric cylinder
      a_n[i] = numr/deno;
      c_n[i] = 2.0*sqr_mu/deno;

      // For incident plane wave
      //a_n[i] = j_n;
      //c_n[i] = j_n;

      // For PEC cylinder
      ////a_n[i] = -j_n*J_ka[i]/H_ka[i];
      //a_n[i] = J_ka[i]/H_ka[i];
      //c_n[i] = 0.0;
    }
  }
  else {            // TE: Hz, Jt
    for (long i=0; i<=expan_term; ++i) {
      ////j_n  = std::exp(-ZJ*double{i}*M_PI/2.0); // j^{-i}
      //j_n = j_nl(i);
      deno = sqr_ep*Hp_ka[i]*J_kda[i]-sqr_mu*H_ka[i]*Jp_kda[i];
      numr = sqr_ep*Jp_ka[i]*J_kda[i]-sqr_mu*J_ka[i]*Jp_kda[i];

      // For dielectric cylinder
      //a_n[i] = -j_n*numr/deno;
      //c_n[i] = j_n*2.0*sqr_mu/(ZJ*M_PI*ka*deno);
      a_n[i] = numr/deno;
      c_n[i] = 2.0*sqr_ep/deno;

      // For incident plane wave
      ////a_n[i] = j_n;
      ////c_n[i] = j_n;
      //a_n[i] = 1.0;
      //c_n[i] = 1.0;

      // For PEC cylinder
      ////a_n[i] = -j_n*Jp_ka[i]/Hp_ka[i];
      //a_n[i] = Jp_ka[i]/Hp_ka[i];
      //c_n[i] = 0.0;
    }
  }
}


void lossy_insersion::getRefField(nym::Vector<double,2> coord, nym::Vector<std::complex<double>,3> &field, nym::Vector<std::complex<double>,3> finc)
{
  double zr, zi, fnu=0;
  long kode=1, m=2, n; // n: highest order
  std::vector<double> cyr, cyi;
  long nz, ierr;
  std::complex<double> B, Bp;
  std::complex<double> j_n;

  field = 0.0;

  nym::Vector<double,2> polar;
  cart2polar(coord-center,polar);
  double rho=polar[0];
  double phi=polar[1]-phi_inc;

  if (TM_TE == 0) { // TM: Ez, Jz
    n=expan_term+1;
    cyr.assign(n,0); cyi.assign(n,0);
    if (rho>=radius_a) {
      zr = rho*k.real(); zi = rho*k.imag();
      zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr.data(), cyi.data(), &nz, &ierr);

      B = std::complex<double>(cyr[0],cyi[0]);
      field[2] = -a_n[0]*B;
      for (long i=1; i<=expan_term; ++i) {
        j_n = j_nl(i);
        B = std::complex<double>(cyr[i],cyi[i]);
        field[2] += -j_n*2.0*a_n[i]*B*std::cos(i*phi);
      }
    }
    else {
      std::cout<<"\n\nError Here.\n\n";
      exit(1);
      /*
      zr = rho*kd.real(); zi = rho*kd.imag();
      zbesj_(&zr, &zi, &fnu, &kode, &n, cyr.data(), cyi.data(), &nz, &ierr);

      B = std::complex<double>(cyr[0],cyi[0]);
      field[2] = c_n[0]*B/(ZJ*M_PI*ka);
      for (long i=1; i<=expan_term; ++i) {
        j_n = j_nl(i);
        B = std::complex<double>(cyr[i],cyi[i]);
        field[2] += j_n/(ZJ*M_PI*ka)*2.0*c_n[i]*B*std::cos(i*phi);
      }
      field[2]-=finc[2];
      */
    }
  }
  else { // TE: Hz, Jt
    n=expan_term+2;
    cyr.assign(n,0); cyi.assign(n,0);
    nym::Vector<std::complex<double>,2> ftmp;
    if (rho>=radius_a) {
      zr = rho*k.real(); zi = rho*k.imag();
      zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr.data(), cyi.data(), &nz, &ierr);

      //B  =   std::complex<double>(cyr[0],cyi[0]);
      Bp = - std::complex<double>(cyr[1],cyi[1]);
      ftmp = 0.0, -ZJ*a_n[0]*Bp;
      for (long i=1; i<=expan_term; ++i) {
        j_n = j_nl(i);
        B  = std::complex<double>(cyr[i],cyi[i]);
        Bp = 0.5*(std::complex<double>(cyr[i-1],cyi[i-1]) - std::complex<double>(cyr[i+1],cyi[i+1]));
        ftmp[0] += -ZJ*j_n*2.0*a_n[i]*double(i)/(rho*k)*B*std::sin(i*phi);
        ftmp[1] += -ZJ*j_n*2.0*a_n[i]*Bp*std::cos(i*phi);
      }
      field = ftmp[0]*std::cos(polar[1])-ftmp[1]*std::sin(polar[1]), ftmp[0]*std::sin(polar[1])+ftmp[1]*std::cos(polar[1]), 0.0;
    }
    else {
      std::cout<<"\n\nError Here.\n\n";
      exit(1);
      /*
      zr = rho*kd.real(); zi = rho*kd.imag();
      zbesj_(&zr, &zi, &fnu, &kode, &n, cyr.data(), cyi.data(), &nz, &ierr);

      //B  =   std::complex<double>(cyr[0],cyi[0]);
      Bp = - std::complex<double>(cyr[1],cyi[1]);
      ftmp = 0.0, c_n[0]*Bp/(M_PI*ka);
      for (long i=1; i<=expan_term; ++i) {
        j_n = j_nl(i);
        B  = std::complex<double>(cyr[i],cyi[i]);
        Bp = 0.5*(std::complex<double>(cyr[i-1],cyi[i-1]) - std::complex<double>(cyr[i+1],cyi[i+1]));
        ftmp[0] += j_n/(M_PI*ka)*2.0*c_n[i]*double(i)/(rho*kd)*B*std::sin(i*phi);
        ftmp[1] += j_n/(M_PI*ka)*2.0*c_n[i]*Bp*std::cos(i*phi);
      }
      field = ftmp[0]*std::cos(polar[1])-ftmp[1]*std::sin(polar[1]), ftmp[0]*std::sin(polar[1])+ftmp[1]*std::cos(polar[1]), 0.0;
      field -= finc;
      */
    }
  }
}


void lossy_insersion::getDeltaField(nym::Vector<double,2> xy, nym::Vector<double,2> xyp, std::complex<double> &efield)
{
  double zr, zi, fnu=0;
  long kode=1, m=2, n=expan_term+1; // n: highest order
  std::vector<double> cyr, cyi;
  long nz, ierr;

  std::vector<std::complex<double> > H_krp, H_kr;  // H_n^(2)(k*rho'), H_n^(2)(k*rho)
  H_krp.assign(n,0); H_kr.assign(n,0);

  nym::Vector<double,2> polar;
  double rho,phi;

  // rho'
  cart2polar(xyp,polar);
  rho=polar[0]; phi=polar[1];
  zr = rho*k.real(); zi = rho*k.imag();
  cyr.assign(n,0); cyi.assign(n,0);
  zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr.data(), cyi.data(), &nz, &ierr);
  for (long i=0; i<n; ++i) H_krp[i] = std::complex<double>(cyr[i],cyi[i]);

  // rho
  cart2polar(xy,polar);
  rho=polar[0]; phi=polar[1]-phi; //phi-phi'
  zr = rho*k.real(); zi = rho*k.imag();
  cyr.assign(n,0); cyi.assign(n,0);
  zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr.data(), cyi.data(), &nz, &ierr);
  for (long i=0; i<n; ++i) H_kr[i] = std::complex<double>(cyr[i],cyi[i]);

  //std::complex<double> coeff = k*eta/4.0;
  std::complex<double> coeff = wMu/4.0;

  efield = 0.0;

  if (rho>=radius_a) {
    efield = coeff*a_n[0]*H_krp[0]*H_kr[0];
    for (long i=1; i<n; ++i) efield += coeff*2.0*a_n[i]*H_krp[i]*H_kr[i]*std::cos(i*phi);
  }
  else {
    //std::cout<<"\n\nScatterer cannot be inside the lossy material insersion.\n\n";
    //exit(1);

    //zr = rho*kd.real(); zi = rho*kd.imag();
    //zbesj_(&zr, &zi, &fnu, &kode, &n, cyr.data(), cyi.data(), &nz, &ierr);
    //std::complex<double> B = std::complex<double>(cyr[0],cyi[0]);
    //efield = coeff/(-ZJ*M_PI*ka)*c_n[0]*H_krp[0]*B;
    //for (long i=1; i<n; ++i) {
    //  B = std::complex<double>(cyr[i],cyi[i]);
    //  efield += coeff/(-ZJ*M_PI*ka)*2.0*c_n[i]*H_krp[i]*B*std::cos(i*phi);
    //}
  }
}


void lossy_insersion::getDeltaField(nym::Vector<double,2> xy, nym::Vector<double,2> xyp,
                                    nym::Vector<std::complex<double>,3> &efield, nym::Vector<std::complex<double>,3> &hfield)
{
  double zr, zi, fnu=0;
  long kode=1, m=2, n=expan_term+2; // n: highest order
  std::vector<double> cyr, cyi;
  long nz, ierr;

  nym::Vector<double,2> polar;
  double rho,rhop,phi,phip,dphi;

  std::complex<double> e = 0.0;
  std::complex<double> hphi = 0.0, hrho = 0.0;
  std::complex<double> tmp;

  if (Ex_In_Equiv == 0) {

    std::vector<std::complex<double> > H_krp;  // H_n^(2)(k*rho')
    H_krp.assign(n,0);

    // rho'
    cart2polar(xyp,polar);
    rhop=polar[0]; phip=polar[1];
    zr = rhop*k.real(); zi = rhop*k.imag();
    cyr.assign(n,0); cyi.assign(n,0);
    zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr.data(), cyi.data(), &nz, &ierr);
    for (long i=0; i<n; ++i) H_krp[i] = std::complex<double>(cyr[i],cyi[i]);

    // rho
    cart2polar(xy,polar);
    rho=polar[0]; phi=polar[1]; dphi=phi-phip; //phi-phi'

    zr = rho*k.real(); zi = rho*k.imag();
    cyr.assign(n,0); cyi.assign(n,0);
    zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr.data(), cyi.data(), &nz, &ierr);

    std::complex<double> H_kr  = std::complex<double>(cyr[0],cyi[0]);
    std::complex<double> Hp_kr = - std::complex<double>(cyr[1],cyi[1]);

    //std::complex<double> coeff = k*eta/4.0;
    std::complex<double> coeff = wMu/4.0;

    tmp  = a_n[0]*H_krp[0];
    e    = tmp*H_kr;
    hphi = tmp*Hp_kr;
    hrho = 0;
    for (long i=1; i<=expan_term; ++i) {
      H_kr  = std::complex<double>(cyr[i],cyi[i]);
      Hp_kr = 0.5*(std::complex<double>(cyr[i-1],cyi[i-1])-std::complex<double>(cyr[i+1],cyi[i+1]));
      tmp   = 2.0*a_n[i]*H_krp[i]*std::cos(i*dphi);
      e    += tmp*H_kr;
      hphi += tmp*Hp_kr;
      tmp   = 2.0*a_n[i]*H_krp[i]*std::sin(i*dphi);
      hrho += tmp*H_kr*double(i);
    }
    e    *= coeff;
    hphi *= coeff/(ZJ*eta);
    hrho *= -ZJ/4.0/rho;
  }
  else if (Ex_In_Equiv == 1) {

    std::vector<std::complex<double> > J_kdrp;  // J_n(kd*rho')
    J_kdrp.assign(n,0);

    // rho'
    cart2polar(xyp,polar);
    rhop=polar[0]; phip=polar[1];
    zr = rhop*kd.real(); zi = rhop*kd.imag();
    cyr.assign(n,0); cyi.assign(n,0);
    zbesj_(&zr, &zi, &fnu, &kode, &n, cyr.data(), cyi.data(), &nz, &ierr);
    for (long i=0; i<n; ++i) J_kdrp[i] = std::complex<double>(cyr[i],cyi[i]);

    // rho
    cart2polar(xy,polar);
    rho=polar[0]; phi=polar[1]; dphi=phi-phip; //phi-phi'

    zr = rho*kd.real(); zi = rho*kd.imag();
    cyr.assign(n,0); cyi.assign(n,0);
    zbesj_(&zr, &zi, &fnu, &kode, &n, cyr.data(), cyi.data(), &nz, &ierr);

    std::complex<double> J_kdr  = std::complex<double>(cyr[0],cyi[0]);
    std::complex<double> Jp_kdr = - std::complex<double>(cyr[1],cyi[1]);

    //std::complex<double> coeff = kd*etad/4.0;
    std::complex<double> coeff = wMud/4.0;

    tmp  = a_n[0]*J_kdrp[0];
    e    = tmp*J_kdr;
    hphi = tmp*Jp_kdr;
    hrho = 0;
    for (long i=1; i<=expan_term; ++i) {
      J_kdr  = std::complex<double>(cyr[i],cyi[i]);
      Jp_kdr = 0.5*(std::complex<double>(cyr[i-1],cyi[i-1])-std::complex<double>(cyr[i+1],cyi[i+1]));
      tmp    = 2.0*a_n[i]*J_kdrp[i]*std::cos(i*dphi);
      e     += tmp*J_kdr;
      hphi  += tmp*Jp_kdr;
      tmp    = 2.0*a_n[i]*J_kdrp[i]*std::sin(i*dphi);
      hrho  += tmp*J_kdr*double(i);
    }
    e    *= coeff;
    hphi *= kd/4.0/ZJ;
    hrho *= -ZJ/4.0/rho;
  }
  else {
    std::cout<<"\n\nTesting point cannot be inside the lossy material insersion.\n\n";
    std::cout<<"Ex_In_Equiv = "<<Ex_In_Equiv<<";\trho = "<<rho<<"\n";
    exit(1);
  }

  efield = 0.0,0.0,e;
  hfield = -hphi*std::sin(phi)+hrho*std::cos(phi), hphi*std::cos(phi)+hrho*std::sin(phi), 0.0;
}
/*
{
  double zr, zi, fnu=0;
  long kode=1, m=2, n=expan_term+2; // n: highest order
  std::vector<double> cyr, cyi;
  long nz, ierr;

  nym::Vector<double,2> polar;
  double rho,rhop,phi,phip,dphi;

  std::complex<double> e = 0.0;
  std::complex<double> hphi = 0.0, hrho = 0.0;
  std::complex<double> tmp;
  std::complex<double> e0,hphi0,hrho0;
  std::complex<double> ei,hphii,hrhoi;

  if (Ex_In_Equiv == 0) {

    std::vector<std::complex<double> > H_krp;  // H_n^(2)(k*rho')
    H_krp.assign(n,0);

    // rho'
    cart2polar(xyp,polar);
    rhop=polar[0]; phip=polar[1];
    zr = rhop*k.real(); zi = rhop*k.imag();
    cyr.assign(n,0); cyi.assign(n,0);
    zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr.data(), cyi.data(), &nz, &ierr);
    for (long i=0; i<n; ++i) H_krp[i] = std::complex<double>(cyr[i],cyi[i]);

    // rho
    cart2polar(xy,polar);
    rho=polar[0]; phi=polar[1]; dphi=phi-phip; //phi-phi'

    zr = rho*k.real(); zi = rho*k.imag();
    cyr.assign(n,0); cyi.assign(n,0);
    zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr.data(), cyi.data(), &nz, &ierr);

    std::complex<double> H_kr  = std::complex<double>(cyr[0],cyi[0]);
    std::complex<double> Hp_kr = - std::complex<double>(cyr[1],cyi[1]);

    std::complex<double> coeff = k*eta/4.0;

    tmp   = a_n[0]*H_krp[0];
    e0    = tmp*H_kr;
    hphi0 = tmp*Hp_kr;

    H_kr  = std::complex<double>(cyr[1],cyi[1]);
    tmp   = 2.0*a_n[1]*H_krp[1]*std::sin(dphi);
    hrho0 = tmp*H_kr;

    e    = e0;
    hphi = hphi0;
    hrho = 0;
    for (long i=1; i<=expan_term; ++i) {
      H_kr  = std::complex<double>(cyr[i],cyi[i]);
      Hp_kr = 0.5*(std::complex<double>(cyr[i-1],cyi[i-1])-std::complex<double>(cyr[i+1],cyi[i+1]));
      tmp   = 2.0*a_n[i]*H_krp[i]*std::cos(i*dphi);
      ei    = tmp*H_kr;
      hphii = tmp*Hp_kr;
      tmp   = 2.0*a_n[i]*H_krp[i]*std::sin(i*dphi);
      hrhoi = tmp*H_kr*double(i);
      e    += ei;
      hphi += hphii;
      hrho += hrhoi;
      if (std::abs(ei/e0)<1E-6 || std::abs(hphii/hphi0)<1E-6 || std::abs(hrhoi/hrho0)<1E-6) break;
    }
    e    *= coeff;
    hphi *= coeff/(ZJ*eta);
    hrho *= -ZJ/4.0/rho;
  }
  else if (Ex_In_Equiv == 1) {

    std::vector<std::complex<double> > J_kdrp;  // J_n(kd*rho')
    J_kdrp.assign(n,0);

    // rho'
    cart2polar(xyp,polar);
    rhop=polar[0]; phip=polar[1];
    zr = rhop*kd.real(); zi = rhop*kd.imag();
    cyr.assign(n,0); cyi.assign(n,0);
    zbesj_(&zr, &zi, &fnu, &kode, &n, cyr.data(), cyi.data(), &nz, &ierr);
    for (long i=0; i<n; ++i) J_kdrp[i] = std::complex<double>(cyr[i],cyi[i]);

    // rho
    cart2polar(xy,polar);
    rho=polar[0]; phi=polar[1]; dphi=phi-phip; //phi-phi'

    zr = rho*kd.real(); zi = rho*kd.imag();
    cyr.assign(n,0); cyi.assign(n,0);
    zbesj_(&zr, &zi, &fnu, &kode, &n, cyr.data(), cyi.data(), &nz, &ierr);

    std::complex<double> J_kdr  = std::complex<double>(cyr[0],cyi[0]);
    std::complex<double> Jp_kdr = - std::complex<double>(cyr[1],cyi[1]);

    std::complex<double> coeff = kd*etad/4.0;

    tmp   = a_n[0]*J_kdrp[0];
    e0    = tmp*J_kdr;
    hphi0 = tmp*Jp_kdr;

    J_kdr = std::complex<double>(cyr[1],cyi[1]);
    tmp   = 2.0*a_n[1]*J_kdrp[1]*std::sin(dphi);
    hrho0 = tmp*J_kdr;

    e    = e0;
    hphi = hphi0;
    hrho = 0;
    for (long i=1; i<=expan_term; ++i) {
      J_kdr = std::complex<double>(cyr[i],cyi[i]);
      Jp_kdr = 0.5*(std::complex<double>(cyr[i-1],cyi[i-1])-std::complex<double>(cyr[i+1],cyi[i+1]));
      tmp = 2.0*a_n[i]*J_kdrp[i]*std::cos(i*dphi);
      ei    = tmp*J_kdr;
      hphii = tmp*Jp_kdr;
      tmp   = 2.0*a_n[i]*J_kdrp[i]*std::sin(i*dphi);
      hrhoi = tmp*J_kdr*double(i);
      e    += ei;
      hphi += hphii;
      hrho += hrhoi;
      if (std::abs(ei/e0)<1E-6 || std::abs(hphii/hphi0)<1E-6 || std::abs(hrhoi/hrho0)<1E-6) break;
    }
    e    *= coeff;
    hphi *= coeff/(ZJ*etad);
    hrho *= -ZJ/4.0/rho;
  }
  else {
    std::cout<<"\n\nTesting point cannot be inside the lossy material insersion.\n\n";
    std::cout<<"Ex_In_Equiv = "<<Ex_In_Equiv<<";\trho = "<<rho<<"\n";
    exit(1);
  }

  efield = 0.0,0.0,e;
  hfield = -hphi*std::sin(phi)+hrho*std::cos(phi), hphi*std::cos(phi)+hrho*std::sin(phi), 0.0;
}
*/


// lossy material is always put as a finite circle
void lossy_insersion::getDeltaField2(nym::Vector<double,2> xy, nym::Vector<double,2> xyp,
                                     nym::Vector<std::complex<double>,3> &efield, nym::Vector<std::complex<double>,3> &hfield)
{
  double zr, zi, fnu=0;
  long kode=1, m=2, n=expan_term+2; // n: highest order
  std::vector<double> cyr, cyi;
  long nz, ierr;

  nym::Vector<double,2> polar;
  double rho,rhop,phi,phip,dphi;

  std::complex<double> e = 0.0;
  std::complex<double> hphi = 0.0, hrho = 0.0;
  std::complex<double> tmp;

  std::vector<std::complex<double> > H_krp;  // H_n^(2)(k*rho')
  H_krp.assign(n,0);

  // rho'
  cart2polar(xyp-center,polar);
  rhop=polar[0]; phip=polar[1];
  zr = rhop*k.real(); zi = rhop*k.imag();
  cyr.assign(n,0); cyi.assign(n,0);
  zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr.data(), cyi.data(), &nz, &ierr);
  for (long i=0; i<n; ++i) H_krp[i] = std::complex<double>(cyr[i],cyi[i]);

  // rho
  cart2polar(xy-center,polar);
  rho=polar[0]; phi=polar[1]; dphi=phi-phip; //phi-phi'

  zr = rho*k.real(); zi = rho*k.imag();
  cyr.assign(n,0); cyi.assign(n,0);
  zbesh_(&zr, &zi, &fnu, &kode, &m, &n, cyr.data(), cyi.data(), &nz, &ierr);

  std::complex<double> H_kr  = std::complex<double>(cyr[0],cyi[0]);
  std::complex<double> Hp_kr = - std::complex<double>(cyr[1],cyi[1]);

  //std::complex<double> coeff = k*eta/4.0;
  std::complex<double> coeff = wMu/4.0;

  tmp  = a_n[0]*H_krp[0];
  e    = tmp*H_kr;
  hphi = tmp*Hp_kr;
  hrho = 0;
  for (long i=1; i<=expan_term; ++i) {
    H_kr  = std::complex<double>(cyr[i],cyi[i]);
    Hp_kr = 0.5*(std::complex<double>(cyr[i-1],cyi[i-1])-std::complex<double>(cyr[i+1],cyi[i+1]));
    tmp   = 2.0*a_n[i]*H_krp[i]*std::cos(i*dphi);
    e    += tmp*H_kr;
    hphi += tmp*Hp_kr;
    tmp   = 2.0*a_n[i]*H_krp[i]*std::sin(i*dphi);
    hrho += tmp*H_kr*double(i);
  }
  e    *= coeff;
  hphi *= coeff/(ZJ*eta);
  hrho *= -ZJ/4.0/rho;

  efield = 0.0,0.0,e;
  hfield = -hphi*std::sin(phi)+hrho*std::cos(phi), hphi*std::cos(phi)+hrho*std::sin(phi), 0.0;
}

