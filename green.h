#ifndef __GREEN__
#define __GREEN__
#include <vector>
#include "tinyvec.h"

void cart2polar(nym::Vector<double,2> xy, nym::Vector<double,2> &rp);

double kernel_func(int nu, nym::Vector<double,3> rFld, nym::Vector<double,3> rSrc, double k);
double kernel_func(double k, double r, double R);
std::complex<double> kernel_func_phi(nym::Vector<double,3> rFld, nym::Vector<double,3> rSrc, double K, double phi);

void Test_Bessel();

void delta_field_free_space(long TM_TE, nym::Vector<double,2> rFld, nym::Vector<double,2> rSrc,
                            std::complex<double> k, std::complex<double> eta,
                            nym::Vector<std::complex<double>,3> &efield,
                            nym::Vector<std::complex<double>,3> &hfield);

void green_func_free_space(nym::Vector<double,2> rFld, nym::Vector<double,2> rSrc,
                           std::complex<double> k, std::complex<double> &green);

void green_func_free_space(nym::Vector<double,2> rFld, nym::Vector<double,2> rSrc,
                           std::complex<double> k, std::complex<double> &green,
                           nym::Vector<std::complex<double>,3> &delGreen);

void plane_wave_point_eval(const double alpha, const std::complex<double> k0, const std::complex<double> eta_r,
                           double theta_dir, double phi_dir, long toward_origin, nym::Vector<double, 3> & xyz,
                           nym::Vector<std::complex<double>, 3> & efield, nym::Vector<std::complex<double>, 3> &hfield);


class lossy_insersion
{
  long TM_TE;
  long Ex_In_Equiv; // 0: external equivalent, insert lossy material in
                   // 1: internal equivalent, insert lossy material out
  double phi_inc;
  long expan_term; // number of terms in the wave expansion
  std::vector<std::complex<double> > a_n, c_n;

  nym::Vector<double,2> center;
  double radius_a;
  std::complex<double> sqr_ep, sqr_mu;
  std::complex<double> eta, etad;
  std::complex<double> k, kd;
  std::complex<double> ka, kda;
  std::complex<double> wMu, wMud;

public:

  lossy_insersion()
  {}

  void init(long terms, long ex_in_equiv, double rhoIpt, double phi_i,
            std::complex<double> eps_in, std::complex<double> mu_in,
            std::complex<double> eps_ex, std::complex<double> mu_ex,
            double omegaMu0, double k0, long tmteIpt);
  void init(long terms, long ex_in_equiv, double rhoInt, double rhoExt, double phi_i,
            std::complex<double> eps_in, std::complex<double> mu_in,
            std::complex<double> eps_ex, std::complex<double> mu_ex,
            double omegaMu0, double k0, long tmteIpt);

  void getRefField(nym::Vector<double,2> coord, nym::Vector<std::complex<double>,3> &field, nym::Vector<std::complex<double>,3> finc);
  void getDeltaField(nym::Vector<double,2> xy, nym::Vector<double,2> xyp, std::complex<double> &efield);
  void getDeltaField(nym::Vector<double,2> xy, nym::Vector<double,2> xyp, nym::Vector<std::complex<double>,3> &efield, nym::Vector<std::complex<double>,3> &hfield);
  void getDeltaField2(nym::Vector<double,2> xy, nym::Vector<double,2> xyp, nym::Vector<std::complex<double>,3> &efield, nym::Vector<std::complex<double>,3> &hfield);

};

#endif
