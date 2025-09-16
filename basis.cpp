#include "basis.h"
#include "env_vars.h"
#include "tinymat.h"

static const long __NORM__ = 0;
static const double CRE1 = 1.0/(sqrt(3.0)/12.0+sqrt(30.0)/60.0);
static const double CGE1 = 1.0/(sqrt(5.0)/20.0+sqrt(30.0)/60.0);
static const double CRF2 = 1.0/(sqrt(70.0)/280.0+sqrt(35.0)/140.0+sqrt(210.0)/840.0);
static const double CGE2 = 1.0/(sqrt(10.0)/60.0+sqrt(70.0)/210.0);
static const double CGF2 = sqrt(105.0);
static const double CRF3 = 1.0/(sqrt(35.0)/1680.0+sqrt(105.0)/1680.0);
static const double CRV3 = 1.0/(sqrt(35.0)/1890.0+sqrt(105.0)/3780.0);
static const double CGE3 = 1.0/(sqrt(70.0)/280.0+sqrt(210.0)/630.0);
static const double CGF3 = 1.0/(sqrt(385.0)/2520.0+sqrt(10.0)/360.0);
static const double CGV3 = sqrt(105.0);
static const double CRF4 = 1.0/(sqrt(231.0)/12320.0+19.0/73920.0*sqrt(77.0)+sqrt(33.0)/10560.0);
static const double CRV4 = 1.0/(sqrt(462.0)/22176.0+sqrt(154.0)/12320.0);
static const double CGE4 = 1.0/(sqrt(8778.0)/4620.0+sqrt(1309.0)/2310.0);
static const double CGF4 = 1.0/(sqrt(33.0)/1980.0+sqrt(1155.0)/13860.0);
static const double CGV4 = 1.0/(sqrt(231.0)/20790.0+2.0/10395.0*sqrt(77.0));


void node_func_point(nym::Vector<double,3> &s, long num_funcs, std::vector<double> &funcVal)
{
  funcVal.resize( num_funcs );

  for (long i=0; i<3; ++i) {
    funcVal[i] = s[i];
    if (i+1 == num_funcs) return;
  }
}


void surface_out_normal(long local_face, const nym::Vector<nym::Vector<double,3>,4> &grads,
                        nym::Vector<double,3> &normal)
{
  // Establish the outward (from the element) normal to the face:
  long innern = 3 - local_face;
  normal = -grads(innern); // points toward outward
  normal /= sqrt(dot(normal,normal)); //outwards normal vector
}


void elem_func_point(nym::Vector<double,4> &s,
                     long num_funcs, long curl_power,
                     const nym::Vector<nym::Vector<double,3>,4> &b,
                     std::vector<nym::Vector<double,3> > &value_funcs, std::vector<bool> &g)
{
  nym::Matrix<nym::Vector<double,3>,4,4> crossmat;
  long edgen[2], facens[3];

  if (curl_power == 1) {
    for (long i=0; i<4; ++i) {
      for (long j=i; j<4; ++j) {
        crossmat(i,j) = cross(b(i),b(j));
        if (i != j) crossmat(j,i) = - crossmat(i,j);
      }
    }
  }

  value_funcs.resize( num_funcs );
  g.resize( num_funcs );

  long n1, n2, n3, func_index;
  // W_1^e space: the first 6 vbfs (Whitney, edge functions):
  for (long i=0; i<6; ++i) {
    n1 = e2v[i][0]; n2 = e2v[i][1];
    if (curl_power == 0) value_funcs[i] = s(n1)*b(n2) - s(n2)*b(n1);
    else value_funcs[i] = 2.0 * crossmat(n1,n2);
    if (__NORM__) value_funcs[i] *= CRE1;
    g[i] = false;
    if (i+1 == num_funcs) return;
  }

  // G_1^e space:
  for (long i=0; i<6; ++i) {
    func_index     = 6 + i;
    n1 = e2v[i][0]; n2 = e2v[i][1];
    if (curl_power == 0) value_funcs[func_index] = s(n1)*b(n2) + s(n2)*b(n1);
    else value_funcs[func_index] = 0;
    if (__NORM__) value_funcs[func_index] *= CGE1;
    g[func_index] = true;
    if (func_index+1 == num_funcs) return;
  }

  // R_2^f space:
  for (long i=0; i<4; ++i) {
    func_index     = 12 + i;
    n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
    if (curl_power == 0) value_funcs[func_index] = - 2.0*s(n1)*s(n2)*b(n3)+s(n2)*s(n3)*b(n1)+s(n3)*s(n1)*b(n2);
    else value_funcs[func_index] = - 3.0*s(n1)*crossmat(n2,n3) - 3.0*s(n2)*crossmat(n1,n3);
    if (__NORM__) value_funcs[func_index] *= CRF2;
    g[func_index] = false;
    if (func_index+1 == num_funcs) return;
  }
  for (long i=0; i<4; ++i) {
    func_index     = 16 + i;
    n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
    if (curl_power == 0) value_funcs[func_index] = - 2.0*s(n2)*s(n3)*b(n1)+s(n3)*s(n1)*b(n2)+s(n1)*s(n2)*b(n3);
    else value_funcs[func_index] = - 3.0*s(n2)*crossmat(n3,n1) - 3.0*s(n3)*crossmat(n2,n1);
    if (__NORM__) value_funcs[func_index] *= CRF2;
    g[func_index] = false;
    if (func_index+1 == num_funcs) return;
  }

  // G_2^e\G_1^e space:
  for (long i=0; i<6; ++i) {
    func_index     = 20 + i;
    n1 = e2v[i][0]; n2 = e2v[i][1];
    if (curl_power == 0) value_funcs[func_index] = s(n1) * (s(n1) - 2.0*s(n2)) * b(n2) - s(n2) * (s(n2) - 2.0*s(n1)) * b(n1);
    else value_funcs[func_index] = 0;
    if (__NORM__) value_funcs[func_index] *= CGE2;
    g[func_index] = true;
    if (func_index+1 == num_funcs) return;
  }

  // G_2^f space:
  for (long i=0; i<4; ++i) {
    func_index     = 26 + i;
    n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
    if (curl_power == 0) value_funcs[func_index] = s(n2)*s(n3)*b(n1) + s(n3)*s(n1)*b(n2) + s(n1)*s(n2)*b(n3);
    else value_funcs[func_index] = 0;
    if (__NORM__) value_funcs[func_index] *= CGF2;
    g[func_index] = true;
    if (func_index+1 == num_funcs) return;
  }

  // R_3^f\R_2^f space:
  for (long i=0; i<4; ++i) {
    func_index     = 30 + i;
    n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
    if (curl_power == 0) value_funcs[func_index] = s(n1) * s(n2) * (s(n1)-s(n2)) * b(n3);
    else value_funcs[func_index] = s(n1)*(s(n1) - 2.0*s(n2))*crossmat(n2,n3) - s(n2)*(s(n2) - 2.0*s(n1))*crossmat(n1,n3);
    if (__NORM__) value_funcs[func_index] *= CRF3;
    g[func_index] = false;
    if (func_index+1 == num_funcs) return;
  }
  for (long i=0; i<4; ++i) {
    func_index     = 34 + i;
    n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
    if (curl_power == 0) value_funcs[func_index] = s(n2) * s(n3) * (s(n2)-s(n3)) * b(n1);
    else value_funcs[func_index] = s(n2)*(s(n2) - 2.0*s(n3))*crossmat(n3,n1) - s(n3)*(s(n3) - 2.0*s(n2))*crossmat(n2,n1);
    if (__NORM__) value_funcs[func_index] *= CRF3;
    g[func_index] = false;
    if (func_index+1 == num_funcs) return;
  }
  for (long i=0; i<4; ++i) {
    func_index     = 38 + i;
    n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
    if (curl_power == 0) value_funcs[func_index] = s(n3) * s(n1) * (s(n3)-s(n1)) * b(n2);
    else value_funcs[func_index] = s(n3)*(s(n3) - 2.0*s(n1))*crossmat(n1,n2) - s(n1)*(s(n1) - 2.0*s(n3))*crossmat(n3,n2);
    if (__NORM__) value_funcs[func_index] *= CRF3;
    g[func_index] = false;
    if (func_index+1 == num_funcs) return;
  }

  // R_3^v space:
  func_index = 42;
  if (curl_power == 0) value_funcs[func_index] = s(0)*s(1)*s(2)*b(3);
  else value_funcs[func_index] = s(1)*s(2)*crossmat(0,3) + s(0)*s(2)*crossmat(1,3) + s(0)*s(1)*crossmat(2,3);
  if (__NORM__) value_funcs[func_index] *= CRV3;
  g[func_index] = false;
  if (func_index+1 == num_funcs) return;
  func_index = 43;
  if (curl_power == 0) value_funcs[func_index] = s(1)*s(2)*s(3)*b(0);
  else value_funcs[func_index] = s(2)*s(3)*crossmat(1,0) + s(1)*s(3)*crossmat(2,0) + s(1)*s(2)*crossmat(3,0);
  if (__NORM__) value_funcs[func_index] *= CRV3;
  g[func_index] = false;
  if (func_index+1 == num_funcs) return;
  func_index = 44;
  if (curl_power == 0) value_funcs[func_index] = s(2)*s(3)*s(0)*b(1);
  else value_funcs[func_index] = s(3)*s(0)*crossmat(2,1) + s(2)*s(0)*crossmat(3,1) + s(2)*s(3)*crossmat(0,1);
  if (__NORM__) value_funcs[func_index] *= CRV3;
  g[func_index] = false;
  if (func_index+1 == num_funcs) return;


  // G_3^e\G_2^e space:
  for (long i=0; i<6; ++i) {
    func_index     = 45 + i;
    n1 = e2v[i][0]; n2 = e2v[i][1];
    if (curl_power == 0) value_funcs[func_index] =  (3*s(n1)*s(n1)*s(n2) + s(n2)*s(n2)*s(n2)-4*s(n1)*s(n2)*s(n2))*b(n1)
          + (3*s(n2)*s(n2)*s(n1) + s(n1)*s(n1)*s(n1)-4*s(n2)*s(n1)*s(n1))*b(n2);
    else value_funcs[func_index] = 0;
    if (__NORM__) value_funcs[func_index] *= CGE3;
    g[func_index] = true;
    if (func_index+1 == num_funcs) return;
  }

  // G_3^f\G_2^f space:
  for (long i=0; i<4; ++i) {
    func_index     = 51 + i;
    n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
    if (curl_power == 0) value_funcs[func_index] = ( 2*s(n1)*s(n2)*s(n3) - s(n3)*s(n2)*s(n2) ) * b(n1)
          - ( 2*s(n1)*s(n2)*s(n3) - s(n3)*s(n1)*s(n1) ) * b(n2)
          + (   s(n2)*s(n1)*s(n1) - s(n1)*s(n2)*s(n2) ) * b(n3);
    else value_funcs[func_index] = 0;
    if (__NORM__) value_funcs[func_index] *= CGF3;
    g[func_index] = true;
    if (func_index+1 == num_funcs) return;
  }
  for (long i=0; i<4; ++i) {
    func_index     = 55 + i;
    n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
    if (curl_power == 0) value_funcs[func_index] = ( 2*s(n2)*s(n3)*s(n1) - s(n1)*s(n3)*s(n3) ) * b(n2)
          - ( 2*s(n2)*s(n3)*s(n1) - s(n1)*s(n2)*s(n2) ) * b(n3)
          + (   s(n3)*s(n2)*s(n2) - s(n2)*s(n3)*s(n3) ) * b(n1);
    else value_funcs[func_index] = 0;
    if (__NORM__) value_funcs[func_index] *= CGF3;
    g[func_index] = true;
    if (func_index+1 == num_funcs) return;
  }

  // G_3^v space:
  func_index = 59;
  if (curl_power == 0) value_funcs[func_index] = s(0)*s(1)*s(2)*b(3) + s(1)*s(2)*s(3)*b(0) + s(2)*s(3)*s(0)*b(1) + s(3)*s(0)*s(1)*b(2);
  else value_funcs[func_index] = 0;
  if (__NORM__) value_funcs[func_index] *= CGV3;
  g[func_index] = true;
  if (func_index+1 == num_funcs) return;

  // R_4^f\R_3^f space:
  for (long i=0; i<4; ++i) {
    func_index     = 60 + i;
    n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
    if (curl_power == 0) value_funcs[func_index] = s(n1)*s(n2)*(s(n1)-s(n2))*(s(n1)-s(n2)) * b(n3);
    else value_funcs[func_index] =  ( 3*s(n1)*s(n1)*s(n2) + s(n2)*s(n2)*s(n2) - 4*s(n2)*s(n2)*s(n1) ) * crossmat(n1,n3)
                                      + ( 3*s(n2)*s(n2)*s(n1) + s(n1)*s(n1)*s(n1) - 4*s(n1)*s(n1)*s(n2) ) * crossmat(n2,n3);
    if (__NORM__) value_funcs[func_index] *= CRF4;
    g[func_index] = false;
    if (func_index+1 == num_funcs) return;
  }
  for (long i=0; i<4; ++i) {
    func_index     = 64 + i;
    n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
    if (curl_power == 0) value_funcs[func_index] = s(n2)*s(n3)*(s(n2)-s(n3))*(s(n2)-s(n3)) * b(n1);
    else value_funcs[func_index] =  ( 3*s(n2)*s(n2)*s(n3) + s(n3)*s(n3)*s(n3) - 4*s(n3)*s(n3)*s(n2) ) * crossmat(n2,n1)
                                      + ( 3*s(n3)*s(n3)*s(n2) + s(n2)*s(n2)*s(n2) - 4*s(n2)*s(n2)*s(n3) ) * crossmat(n3,n1);
    if (__NORM__) value_funcs[func_index] *= CRF4;
    g[func_index] = false;
    if (func_index+1 == num_funcs) return;
  }
  for (long i=0; i<4; ++i) {
    func_index     = 68 + i;
    n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
    if (curl_power == 0) value_funcs[func_index] = s(n3)*s(n1)*(s(n3)-s(n1))*(s(n3)-s(n1)) * b(n2);
    else value_funcs[func_index] =  ( 3*s(n3)*s(n3)*s(n1) + s(n1)*s(n1)*s(n1) - 4*s(n1)*s(n1)*s(n3) ) * crossmat(n3,n2)
                                      + ( 3*s(n1)*s(n1)*s(n3) + s(n3)*s(n3)*s(n3) - 4*s(n3)*s(n3)*s(n1) ) * crossmat(n1,n2);
    if (__NORM__) value_funcs[func_index] *= CRF4;
    g[func_index] = false;
    if (func_index+1 == num_funcs) return;
  }
  for (long i=0; i<4; ++i) {
    func_index     = 72 + i;
    n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
    if (curl_power == 0) value_funcs[func_index] = s(n1)*s(n2)*s(n3)*(s(n1)-s(n2)) * b(n3)
          + s(n2)*s(n3)*s(n1)*(s(n2)-s(n3)) * b(n1)
          + s(n3)*s(n1)*s(n2)*(s(n3)-s(n1)) * b(n2);
    else value_funcs[func_index] =(   2*s(n1)*s(n2)*s(n3) - s(n3)*s(n2)*s(n2) ) * crossmat(n1,n3)
                                    + ( - 2*s(n1)*s(n2)*s(n3) + s(n3)*s(n1)*s(n1) ) * crossmat(n2,n3)
                                    + (   2*s(n2)*s(n3)*s(n1) - s(n1)*s(n3)*s(n3) ) * crossmat(n2,n1)
                                    + ( - 2*s(n2)*s(n3)*s(n1) + s(n1)*s(n2)*s(n2) ) * crossmat(n3,n1)
                                    + (   2*s(n3)*s(n1)*s(n2) - s(n2)*s(n1)*s(n1) ) * crossmat(n3,n2)
                                    + ( - 2*s(n3)*s(n1)*s(n2) + s(n2)*s(n3)*s(n3) ) * crossmat(n1,n2);
    if (__NORM__) value_funcs[func_index] *= CRF4;
    g[func_index] = false;
    if (func_index+1 == num_funcs) return;
  }

  // R_4^v\R_3^v space:
  func_index = 76;
  if (curl_power == 0) value_funcs[func_index] = s(0)*s(0)*s(1)*s(2)*b(3);
  else value_funcs[func_index] = 2*s(0)*s(1)*s(2)*crossmat(0,3) + s(0)*s(0)*s(2)*crossmat(1,3) + s(0)*s(0)*s(1)*crossmat(2,3);
  if (__NORM__) value_funcs[func_index] *= CRV4;
  g[func_index] = false;
  if (func_index+1 == num_funcs) return;
  func_index = 77;
  if (curl_power == 0) value_funcs[func_index] = s(1)*s(1)*s(2)*s(3)*b(0);
  else value_funcs[func_index] = 2*s(1)*s(2)*s(3)*crossmat(1,0) + s(1)*s(1)*s(3)*crossmat(2,0) + s(1)*s(1)*s(2)*crossmat(3,0);
  if (__NORM__) value_funcs[func_index] *= CRV4;
  g[func_index] = false;
  if (func_index+1 == num_funcs) return;
  func_index = 78;
  if (curl_power == 0) value_funcs[func_index] = s(2)*s(2)*s(3)*s(0)*b(1);
  else value_funcs[func_index] = 2*s(2)*s(3)*s(0)*crossmat(2,1) + s(2)*s(2)*s(0)*crossmat(3,1) + s(2)*s(2)*s(3)*crossmat(0,1);
  if (__NORM__) value_funcs[func_index] *= CRV4;
  g[func_index] = false;
  if (func_index+1 == num_funcs) return;
  func_index = 79;
  if (curl_power == 0) value_funcs[func_index] = s(1)*s(1)*s(0)*s(2)*b(3);
  else value_funcs[func_index] = 2*s(1)*s(0)*s(2)*crossmat(1,3) + s(1)*s(1)*s(2)*crossmat(0,3) + s(1)*s(1)*s(0)*crossmat(2,3);
  if (__NORM__) value_funcs[func_index] *= CRV4;
  g[func_index] = false;
  if (func_index+1 == num_funcs) return;
  func_index = 80;
  if (curl_power == 0) value_funcs[func_index] = s(0)*s(2)*s(2)*s(1)*b(3);
  else value_funcs[func_index] = 2*s(2)*s(0)*s(1)*crossmat(2,3) + s(2)*s(2)*s(1)*crossmat(0,3) + s(2)*s(2)*s(0)*crossmat(1,3);
  if (__NORM__) value_funcs[func_index] *= CRV4;
  g[func_index] = false;
  if (func_index+1 == num_funcs) return;
  func_index = 81;
  if (curl_power == 0) value_funcs[func_index] = s(1)*s(2)*s(2)*s(3)*b(0);
  else value_funcs[func_index] = 2*s(2)*s(1)*s(3)*crossmat(2,0) + s(2)*s(2)*s(3)*crossmat(1,0) + s(2)*s(2)*s(1)*crossmat(3,0);
  if (__NORM__) value_funcs[func_index] *= CRV4;
  g[func_index] = false;
  if (func_index+1 == num_funcs) return;
  func_index = 82;
  if (curl_power == 0) value_funcs[func_index] = s(1)*s(3)*s(3)*s(2)*b(0);
  else value_funcs[func_index] = 2*s(3)*s(1)*s(2)*crossmat(3,0) + s(3)*s(3)*s(2)*crossmat(1,0) + s(3)*s(3)*s(1)*crossmat(2,0);
  if (__NORM__) value_funcs[func_index] *= CRV4;
  g[func_index] = false;
  if (func_index+1 == num_funcs) return;
  func_index = 83;
  if (curl_power == 0) value_funcs[func_index] = s(2)*s(3)*s(3)*s(0)*b(1);
  else value_funcs[func_index] = 2*s(3)*s(2)*s(0)*crossmat(3,1) + s(3)*s(3)*s(0)*crossmat(2,1) + s(3)*s(3)*s(2)*crossmat(0,1);
  if (__NORM__) value_funcs[func_index] *= CRV4;
  g[func_index] = false;
  if (func_index+1 == num_funcs) return;

  // G_4^e\G_3^e space:
  for (long i=0; i<6; ++i) {
    func_index     = 84 + i;
    n1 = e2v[i][0]; n2 = e2v[i][1];
    if (curl_power == 0) value_funcs[func_index] =  (-s(n2)*s(n2)*s(n2)*s(n2)+6*s(n1)*s(n2)*s(n2)*s(n2)-9*s(n1)*s(n1)*s(n2)*s(n2)+4*s(n1)*s(n1)*s(n1)*s(n2))*b(n1)
          + ( s(n1)*s(n1)*s(n1)*s(n1)-6*s(n2)*s(n1)*s(n1)*s(n1)+9*s(n2)*s(n2)*s(n1)*s(n1)-4*s(n2)*s(n2)*s(n2)*s(n1))*b(n2);
    else value_funcs[func_index] = 0;
    if (__NORM__) value_funcs[func_index] *= CGE4;
    g[func_index] = true;
    if (func_index+1 == num_funcs) return;
  }

  // G_4^f\G_3^f space:
  for (long i=0; i<4; ++i) {
    func_index     = 90 + i;
    n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
    if (curl_power == 0) value_funcs[func_index] = 2*s(n1)*s(n2)*s(n2)*s(n3)*b(n1) + 2*s(n2)*s(n1)*s(n1)*s(n3)*b(n2) + s(n1)*s(n1)*s(n2)*s(n2)*b(n3);
    else value_funcs[func_index] = 0;
    if (__NORM__) value_funcs[func_index] *= CGF4;
    g[func_index] = true;
    if (func_index+1 == num_funcs) return;
  }
  for (long i=0; i<4; ++i) {
    func_index     = 94 + i;
    n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
    if (curl_power == 0) value_funcs[func_index] = 2*s(n2)*s(n3)*s(n3)*s(n1)*b(n2) + 2*s(n3)*s(n2)*s(n2)*s(n1)*b(n3) + s(n2)*s(n2)*s(n3)*s(n3)*b(n1);
    else value_funcs[func_index] = 0;
    if (__NORM__) value_funcs[func_index] *= CGF4;
    g[func_index] = true;
    if (func_index+1 == num_funcs) return;
  }
  for (long i=0; i<4; ++i) {
    func_index     = 98 + i;
    n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
    if (curl_power == 0) value_funcs[func_index] = 2*s(n3)*s(n1)*s(n1)*s(n2)*b(n3) + 2*s(n1)*s(n3)*s(n3)*s(n2)*b(n1) + s(n3)*s(n3)*s(n1)*s(n1)*b(n2);
    else value_funcs[func_index] = 0;
    if (__NORM__) value_funcs[func_index] *= CGF4;
    g[func_index] = true;
    if (func_index+1 == num_funcs) return;
  }

  // G_4^v\G_3^v space:
  func_index = 102;
  if (curl_power == 0) value_funcs[func_index] = 2*s(0)*s(1)*s(2)*s(3)*b(0)+s(0)*s(0)*(s(2)*s(3)*b(1)+s(1)*s(3)*b(2)+s(1)*s(2)*b(3));
  else value_funcs[func_index] = 0;
  if (__NORM__) value_funcs[func_index] *= CGV4;
  g[func_index] = true;
  if (func_index+1 == num_funcs) return;
  func_index = 103;
  if (curl_power == 0) value_funcs[func_index] = 2*s(1)*s(2)*s(3)*s(0)*b(1)+s(1)*s(1)*(s(3)*s(0)*b(2)+s(2)*s(0)*b(3)+s(2)*s(3)*b(0));
  else value_funcs[func_index] = 0;
  if (__NORM__) value_funcs[func_index] *= CGV4;
  g[func_index] = true;
  if (func_index+1 == num_funcs) return;
  func_index = 104;
  if (curl_power == 0) value_funcs[func_index] = 2*s(2)*s(3)*s(0)*s(1)*b(2)+s(2)*s(2)*(s(0)*s(1)*b(3)+s(3)*s(1)*b(0)+s(3)*s(0)*b(1));
  else value_funcs[func_index] = 0;
  if (__NORM__) value_funcs[func_index] *= CGV4;
  g[func_index] = true;
  if (func_index+1 == num_funcs) return;
}


void elem_func_point(long opt, nym::Vector<double,4> &s,
                     long num_funcs, long curl_power,
                     const nym::Vector<nym::Vector<double,3>,4> &b,
                     std::vector<nym::Vector<double,3> > &value_funcs)
{
  nym::Matrix<nym::Vector<double,3>,4,4> crossmat;
  long edgen[2], facens[3];

  if (curl_power == 1) {
    for (long i=0; i<4; ++i) {
      for (long j=i; j<4; ++j) {
        crossmat(i,j) = cross(b(i),b(j));
        if (i != j) crossmat(j,i) = - crossmat(i,j);
      }
    }
  }

  value_funcs.resize( num_funcs );

  long n1, n2, n3, func_index;

  if (opt == 0) // rot
  {
    // W_1^e space: the first 6 vbfs (Whitney, edge functions):
    for (long i=0; i<6; ++i) {
      n1 = e2v[i][0]; n2 = e2v[i][1];
      if (curl_power == 0) value_funcs[i] = s(n1)*b(n2) - s(n2)*b(n1);
      else value_funcs[i] = 2.0 * crossmat(n1,n2);
      if (__NORM__) value_funcs[i] *= CRE1;
      if (i+1 == num_funcs) return;
    }

    // R_2^f space:
    for (long i=0; i<4; ++i) {
      func_index     = 6 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      if (curl_power == 0) value_funcs[func_index] = - 2.0*s(n1)*s(n2)*b(n3)+s(n2)*s(n3)*b(n1)+s(n3)*s(n1)*b(n2);
      else value_funcs[func_index] = - 3.0*s(n1)*crossmat(n2,n3) - 3.0*s(n2)*crossmat(n1,n3);
      if (__NORM__) value_funcs[func_index] *= CRF2;
      if (func_index+1 == num_funcs) return;
    }
    for (long i=0; i<4; ++i) {
      func_index     = 10 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      if (curl_power == 0) value_funcs[func_index] = - 2.0*s(n2)*s(n3)*b(n1)+s(n3)*s(n1)*b(n2)+s(n1)*s(n2)*b(n3);
      else value_funcs[func_index] = - 3.0*s(n2)*crossmat(n3,n1) - 3.0*s(n3)*crossmat(n2,n1);
      if (__NORM__) value_funcs[func_index] *= CRF2;
      if (func_index+1 == num_funcs) return;
    }

    // R_3^f\R_2^f space:
    for (long i=0; i<4; ++i) {
      func_index     = 14 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      if (curl_power == 0) value_funcs[func_index] = s(n1) * s(n2) * (s(n1)-s(n2)) * b(n3);
      else value_funcs[func_index] = s(n1)*(s(n1) - 2.0*s(n2))*crossmat(n2,n3) - s(n2)*(s(n2) - 2.0*s(n1))*crossmat(n1,n3);
      if (__NORM__) value_funcs[func_index] *= CRF3;
      if (func_index+1 == num_funcs) return;
    }
    for (long i=0; i<4; ++i) {
      func_index     = 18 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      if (curl_power == 0) value_funcs[func_index] = s(n2) * s(n3) * (s(n2)-s(n3)) * b(n1);
      else value_funcs[func_index] = s(n2)*(s(n2) - 2.0*s(n3))*crossmat(n3,n1) - s(n3)*(s(n3) - 2.0*s(n2))*crossmat(n2,n1);
      if (__NORM__) value_funcs[func_index] *= CRF3;
      if (func_index+1 == num_funcs) return;
    }
    for (long i=0; i<4; ++i) {
      func_index     = 22 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      if (curl_power == 0) value_funcs[func_index] = s(n3) * s(n1) * (s(n3)-s(n1)) * b(n2);
      else value_funcs[func_index] = s(n3)*(s(n3) - 2.0*s(n1))*crossmat(n1,n2) - s(n1)*(s(n1) - 2.0*s(n3))*crossmat(n3,n2);
      if (__NORM__) value_funcs[func_index] *= CRF3;
      if (func_index+1 == num_funcs) return;
    }

    // R_3^v space:
    func_index = 26;
    if (curl_power == 0) value_funcs[func_index] = s(0)*s(1)*s(2)*b(3);
    else value_funcs[func_index] = s(1)*s(2)*crossmat(0,3) + s(0)*s(2)*crossmat(1,3) + s(0)*s(1)*crossmat(2,3);
    if (__NORM__) value_funcs[func_index] *= CRV3;
    if (func_index+1 == num_funcs) return;
    func_index = 27;
    if (curl_power == 0) value_funcs[func_index] = s(1)*s(2)*s(3)*b(0);
    else value_funcs[func_index] = s(2)*s(3)*crossmat(1,0) + s(1)*s(3)*crossmat(2,0) + s(1)*s(2)*crossmat(3,0);
    if (__NORM__) value_funcs[func_index] *= CRV3;
    if (func_index+1 == num_funcs) return;
    func_index = 28;
    if (curl_power == 0) value_funcs[func_index] = s(2)*s(3)*s(0)*b(1);
    else value_funcs[func_index] = s(3)*s(0)*crossmat(2,1) + s(2)*s(0)*crossmat(3,1) + s(2)*s(3)*crossmat(0,1);
    if (__NORM__) value_funcs[func_index] *= CRV3;
    if (func_index+1 == num_funcs) return;

    // R_4^f\R_3^f space:
    for (long i=0; i<4; ++i) {
      func_index     = 29 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      if (curl_power == 0) value_funcs[func_index] = s(n1)*s(n2)*(s(n1)-s(n2))*(s(n1)-s(n2)) * b(n3);
      else value_funcs[func_index] =  ( 3*s(n1)*s(n1)*s(n2) + s(n2)*s(n2)*s(n2) - 4*s(n2)*s(n2)*s(n1) ) * crossmat(n1,n3)
                                        + ( 3*s(n2)*s(n2)*s(n1) + s(n1)*s(n1)*s(n1) - 4*s(n1)*s(n1)*s(n2) ) * crossmat(n2,n3);
      if (__NORM__) value_funcs[func_index] *= CRF4;
      if (func_index+1 == num_funcs) return;
    }
    for (long i=0; i<4; ++i) {
      func_index     = 33 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      if (curl_power == 0) value_funcs[func_index] = s(n2)*s(n3)*(s(n2)-s(n3))*(s(n2)-s(n3)) * b(n1);
      else value_funcs[func_index] =  ( 3*s(n2)*s(n2)*s(n3) + s(n3)*s(n3)*s(n3) - 4*s(n3)*s(n3)*s(n2) ) * crossmat(n2,n1)
                                        + ( 3*s(n3)*s(n3)*s(n2) + s(n2)*s(n2)*s(n2) - 4*s(n2)*s(n2)*s(n3) ) * crossmat(n3,n1);
      if (__NORM__) value_funcs[func_index] *= CRF4;
      if (func_index+1 == num_funcs) return;
    }
    for (long i=0; i<4; ++i) {
      func_index     = 37 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      if (curl_power == 0) value_funcs[func_index] = s(n3)*s(n1)*(s(n3)-s(n1))*(s(n3)-s(n1)) * b(n2);
      else value_funcs[func_index] =  ( 3*s(n3)*s(n3)*s(n1) + s(n1)*s(n1)*s(n1) - 4*s(n1)*s(n1)*s(n3) ) * crossmat(n3,n2)
                                        + ( 3*s(n1)*s(n1)*s(n3) + s(n3)*s(n3)*s(n3) - 4*s(n3)*s(n3)*s(n1) ) * crossmat(n1,n2);
      if (__NORM__) value_funcs[func_index] *= CRF4;
      if (func_index+1 == num_funcs) return;
    }
    for (long i=0; i<4; ++i) {
      func_index     = 41 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      if (curl_power == 0) value_funcs[func_index] = s(n1)*s(n2)*s(n3)*(s(n1)-s(n2)) * b(n3)
            + s(n2)*s(n3)*s(n1)*(s(n2)-s(n3)) * b(n1)
            + s(n3)*s(n1)*s(n2)*(s(n3)-s(n1)) * b(n2);
      else value_funcs[func_index] =(   2*s(n1)*s(n2)*s(n3) - s(n3)*s(n2)*s(n2) ) * crossmat(n1,n3)
                                      + ( - 2*s(n1)*s(n2)*s(n3) + s(n3)*s(n1)*s(n1) ) * crossmat(n2,n3)
                                      + (   2*s(n2)*s(n3)*s(n1) - s(n1)*s(n3)*s(n3) ) * crossmat(n2,n1)
                                      + ( - 2*s(n2)*s(n3)*s(n1) + s(n1)*s(n2)*s(n2) ) * crossmat(n3,n1)
                                      + (   2*s(n3)*s(n1)*s(n2) - s(n2)*s(n1)*s(n1) ) * crossmat(n3,n2)
                                      + ( - 2*s(n3)*s(n1)*s(n2) + s(n2)*s(n3)*s(n3) ) * crossmat(n1,n2);
      if (__NORM__) value_funcs[func_index] *= CRF4;
      if (func_index+1 == num_funcs) return;
    }

    // R_4^v\R_3^v space:
    func_index = 45;
    if (curl_power == 0) value_funcs[func_index] = s(0)*s(0)*s(1)*s(2)*b(3);
    else value_funcs[func_index] = 2*s(0)*s(1)*s(2)*crossmat(0,3) + s(0)*s(0)*s(2)*crossmat(1,3) + s(0)*s(0)*s(1)*crossmat(2,3);
    if (__NORM__) value_funcs[func_index] *= CRV4;
    if (func_index+1 == num_funcs) return;
    func_index = 46;
    if (curl_power == 0) value_funcs[func_index] = s(1)*s(1)*s(2)*s(3)*b(0);
    else value_funcs[func_index] = 2*s(1)*s(2)*s(3)*crossmat(1,0) + s(1)*s(1)*s(3)*crossmat(2,0) + s(1)*s(1)*s(2)*crossmat(3,0);
    if (__NORM__) value_funcs[func_index] *= CRV4;
    if (func_index+1 == num_funcs) return;
    func_index = 47;
    if (curl_power == 0) value_funcs[func_index] = s(2)*s(2)*s(3)*s(0)*b(1);
    else value_funcs[func_index] = 2*s(2)*s(3)*s(0)*crossmat(2,1) + s(2)*s(2)*s(0)*crossmat(3,1) + s(2)*s(2)*s(3)*crossmat(0,1);
    if (__NORM__) value_funcs[func_index] *= CRV4;
    if (func_index+1 == num_funcs) return;
    func_index = 48;
    if (curl_power == 0) value_funcs[func_index] = s(1)*s(1)*s(0)*s(2)*b(3);
    else value_funcs[func_index] = 2*s(1)*s(0)*s(2)*crossmat(1,3) + s(1)*s(1)*s(2)*crossmat(0,3) + s(1)*s(1)*s(0)*crossmat(2,3);
    if (__NORM__) value_funcs[func_index] *= CRV4;
    if (func_index+1 == num_funcs) return;
    func_index = 49;
    if (curl_power == 0) value_funcs[func_index] = s(0)*s(2)*s(2)*s(1)*b(3);
    else value_funcs[func_index] = 2*s(2)*s(0)*s(1)*crossmat(2,3) + s(2)*s(2)*s(1)*crossmat(0,3) + s(2)*s(2)*s(0)*crossmat(1,3);
    if (__NORM__) value_funcs[func_index] *= CRV4;
    if (func_index+1 == num_funcs) return;
    func_index = 50;
    if (curl_power == 0) value_funcs[func_index] = s(1)*s(2)*s(2)*s(3)*b(0);
    else value_funcs[func_index] = 2*s(2)*s(1)*s(3)*crossmat(2,0) + s(2)*s(2)*s(3)*crossmat(1,0) + s(2)*s(2)*s(1)*crossmat(3,0);
    if (__NORM__) value_funcs[func_index] *= CRV4;
    if (func_index+1 == num_funcs) return;
    func_index = 51;
    if (curl_power == 0) value_funcs[func_index] = s(1)*s(3)*s(3)*s(2)*b(0);
    else value_funcs[func_index] = 2*s(3)*s(1)*s(2)*crossmat(3,0) + s(3)*s(3)*s(2)*crossmat(1,0) + s(3)*s(3)*s(1)*crossmat(2,0);
    if (__NORM__) value_funcs[func_index] *= CRV4;
    if (func_index+1 == num_funcs) return;
    func_index = 52;
    if (curl_power == 0) value_funcs[func_index] = s(2)*s(3)*s(3)*s(0)*b(1);
    else value_funcs[func_index] = 2*s(3)*s(2)*s(0)*crossmat(3,1) + s(3)*s(3)*s(0)*crossmat(2,1) + s(3)*s(3)*s(2)*crossmat(0,1);
    if (__NORM__) value_funcs[func_index] *= CRV4;
    if (func_index+1 == num_funcs) return;
  }

  else // grad
  {
    // grad:
    for (long i=0; i<4; ++i) {
      value_funcs[i] = b(i);
      if (i+1 == num_funcs) return;
    }

    // G_1^e space:
    for (long i=0; i<6; ++i) {
      func_index     = 4 + i;
      n1 = e2v[i][0]; n2 = e2v[i][1];
      value_funcs[func_index] = s(n1)*b(n2) + s(n2)*b(n1);
      if (__NORM__) value_funcs[func_index] *= CGE1;
      if (func_index+1 == num_funcs) return;
    }

    // G_2^e\G_1^e space:
    for (long i=0; i<6; ++i) {
      func_index     = 10 + i;
      n1 = e2v[i][0]; n2 = e2v[i][1];
      value_funcs[func_index] = s(n1) * (s(n1) - 2.0*s(n2)) * b(n2) - s(n2) * (s(n2) - 2.0*s(n1)) * b(n1);
      if (__NORM__) value_funcs[func_index] *= CGE2;
      if (func_index+1 == num_funcs) return;
    }

    // G_2^f space:
    for (long i=0; i<4; ++i) {
      func_index     = 16 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      value_funcs[func_index] = s(n2)*s(n3)*b(n1) + s(n3)*s(n1)*b(n2) + s(n1)*s(n2)*b(n3);
      if (__NORM__) value_funcs[func_index] *= CGF2;
      if (func_index+1 == num_funcs) return;
    }

    // G_3^e\G_2^e space:
    for (long i=0; i<6; ++i) {
      func_index     = 20 + i;
      n1 = e2v[i][0]; n2 = e2v[i][1];
      value_funcs[func_index] =  (3*s(n1)*s(n1)*s(n2) + s(n2)*s(n2)*s(n2)-4*s(n1)*s(n2)*s(n2))*b(n1)
                                 + (3*s(n2)*s(n2)*s(n1) + s(n1)*s(n1)*s(n1)-4*s(n2)*s(n1)*s(n1))*b(n2);
      if (__NORM__) value_funcs[func_index] *= CGE3;
      if (func_index+1 == num_funcs) return;
    }

    // G_3^f\G_2^f space:
    for (long i=0; i<4; ++i) {
      func_index     = 26 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      value_funcs[func_index] = ( 2*s(n1)*s(n2)*s(n3) - s(n3)*s(n2)*s(n2) ) * b(n1)
                                - ( 2*s(n1)*s(n2)*s(n3) - s(n3)*s(n1)*s(n1) ) * b(n2)
                                + (   s(n2)*s(n1)*s(n1) - s(n1)*s(n2)*s(n2) ) * b(n3);
      if (__NORM__) value_funcs[func_index] *= CGF3;
      if (func_index+1 == num_funcs) return;
    }
    for (long i=0; i<4; ++i) {
      func_index     = 30 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      value_funcs[func_index] = ( 2*s(n2)*s(n3)*s(n1) - s(n1)*s(n3)*s(n3) ) * b(n2)
                                - ( 2*s(n2)*s(n3)*s(n1) - s(n1)*s(n2)*s(n2) ) * b(n3)
                                + (   s(n3)*s(n2)*s(n2) - s(n2)*s(n3)*s(n3) ) * b(n1);
      if (__NORM__) value_funcs[func_index] *= CGF3;
      if (func_index+1 == num_funcs) return;
    }

    // G_3^v space:
    func_index = 34;
    value_funcs[func_index] = s(0)*s(1)*s(2)*b(3) + s(1)*s(2)*s(3)*b(0) + s(2)*s(3)*s(0)*b(1) + s(3)*s(0)*s(1)*b(2);
    if (__NORM__) value_funcs[func_index] *= CGV3;
    if (func_index+1 == num_funcs) return;

    // G_4^e\G_3^e space:
    for (long i=0; i<6; ++i) {
      func_index     = 35 + i;
      n1 = e2v[i][0]; n2 = e2v[i][1];
      value_funcs[func_index] =  (-s(n2)*s(n2)*s(n2)*s(n2)+6*s(n1)*s(n2)*s(n2)*s(n2)-9*s(n1)*s(n1)*s(n2)*s(n2)+4*s(n1)*s(n1)*s(n1)*s(n2))*b(n1)
                                 + ( s(n1)*s(n1)*s(n1)*s(n1)-6*s(n2)*s(n1)*s(n1)*s(n1)+9*s(n2)*s(n2)*s(n1)*s(n1)-4*s(n2)*s(n2)*s(n2)*s(n1))*b(n2);
      if (__NORM__) value_funcs[func_index] *= CGE4;
      if (func_index+1 == num_funcs) return;
    }

    // G_4^f\G_3^f space:
    for (long i=0; i<4; ++i) {
      func_index     = 41 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      value_funcs[func_index] = 2*s(n1)*s(n2)*s(n2)*s(n3)*b(n1) + 2*s(n2)*s(n1)*s(n1)*s(n3)*b(n2) + s(n1)*s(n1)*s(n2)*s(n2)*b(n3);
      if (__NORM__) value_funcs[func_index] *= CGF4;
      if (func_index+1 == num_funcs) return;
    }
    for (long i=0; i<4; ++i) {
      func_index     = 45 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      value_funcs[func_index] = 2*s(n2)*s(n3)*s(n3)*s(n1)*b(n2) + 2*s(n3)*s(n2)*s(n2)*s(n1)*b(n3) + s(n2)*s(n2)*s(n3)*s(n3)*b(n1);
      if (__NORM__) value_funcs[func_index] *= CGF4;
      if (func_index+1 == num_funcs) return;
    }
    for (long i=0; i<4; ++i) {
      func_index     = 49 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      value_funcs[func_index] = 2*s(n3)*s(n1)*s(n1)*s(n2)*b(n3) + 2*s(n1)*s(n3)*s(n3)*s(n2)*b(n1) + s(n3)*s(n3)*s(n1)*s(n1)*b(n2);
      if (__NORM__) value_funcs[func_index] *= CGF4;
      if (func_index+1 == num_funcs) return;
    }

    // G_4^v\G_3^v space:
    func_index = 53;
    value_funcs[func_index] = 2*s(0)*s(1)*s(2)*s(3)*b(0)+s(0)*s(0)*(s(2)*s(3)*b(1)+s(1)*s(3)*b(2)+s(1)*s(2)*b(3));
    if (__NORM__) value_funcs[func_index] *= CGV4;
    if (func_index+1 == num_funcs) return;
    func_index = 54;
    value_funcs[func_index] = 2*s(1)*s(2)*s(3)*s(0)*b(1)+s(1)*s(1)*(s(3)*s(0)*b(2)+s(2)*s(0)*b(3)+s(2)*s(3)*b(0));
    if (__NORM__) value_funcs[func_index] *= CGV4;
    if (func_index+1 == num_funcs) return;
    func_index = 55;
    value_funcs[func_index] = 2*s(2)*s(3)*s(0)*s(1)*b(2)+s(2)*s(2)*(s(0)*s(1)*b(3)+s(3)*s(1)*b(0)+s(3)*s(0)*b(1));
    if (__NORM__) value_funcs[func_index] *= CGV4;
    if (func_index+1 == num_funcs) return;
  }

}


void scal_func_point(nym::Vector<double,4> &s, long num_funcs, std::vector<double> &value_funcs)
{
  value_funcs.resize( num_funcs );

  long n1, n2, n3, func_index;

    // grad:
    for (long i=0; i<4; ++i) {
      value_funcs[i] = s(i);
      if (i+1 == num_funcs) return;
    }

    // G_1^e space:
    for (long i=0; i<6; ++i) {
      func_index     = 4 + i;
      n1 = e2v[i][0]; n2 = e2v[i][1];
      value_funcs[func_index] = s(n1)*s(n2);
      if (__NORM__) value_funcs[func_index] *= CGE1;
      if (func_index+1 == num_funcs) return;
    }

    // G_2^e\G_1^e space:
    for (long i=0; i<6; ++i) {
      func_index     = 10 + i;
      n1 = e2v[i][0]; n2 = e2v[i][1];
      value_funcs[func_index] = s(n1)*s(n2)*(s(n1)-s(n2));
      if (__NORM__) value_funcs[func_index] *= CGE2;
      if (func_index+1 == num_funcs) return;
    }

    // G_2^f space:
    for (long i=0; i<4; ++i) {
      func_index     = 16 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      value_funcs[func_index] = s(n1)*s(n2)*s(n3);
      if (__NORM__) value_funcs[func_index] *= CGF2;
      if (func_index+1 == num_funcs) return;
    }

    // G_3^e\G_2^e space:
    for (long i=0; i<6; ++i) {
      func_index     = 20 + i;
      n1 = e2v[i][0]; n2 = e2v[i][1];
      value_funcs[func_index] = s(n1)*s(n2)*(s(n1)-s(n2))*(s(n1)-s(n2));
      if (__NORM__) value_funcs[func_index] *= CGE3;
      if (func_index+1 == num_funcs) return;
    }

    // G_3^f\G_2^f space:
    for (long i=0; i<4; ++i) {
      func_index     = 26 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      value_funcs[func_index] = s(n1)*s(n2)*s(n3)*(s(n1)-s(n2));
      if (__NORM__) value_funcs[func_index] *= CGF3;
      if (func_index+1 == num_funcs) return;
    }
    for (long i=0; i<4; ++i) {
      func_index     = 30 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      value_funcs[func_index] = s(n1)*s(n2)*s(n3)*(s(n2)-s(n3));
      if (__NORM__) value_funcs[func_index] *= CGF3;
      if (func_index+1 == num_funcs) return;
    }

    // G_3^v space:
    func_index = 34;
    value_funcs[func_index] = s(0)*s(1)*s(2)*s(3);
    if (__NORM__) value_funcs[func_index] *= CGV3;
    if (func_index+1 == num_funcs) return;

    // G_4^e\G_3^e space:
    for (long i=0; i<6; ++i) {
      func_index     = 35 + i;
      n1 = e2v[i][0]; n2 = e2v[i][1];
      value_funcs[func_index] = s(n1)*s(n2)*(s(n1)-s(n2))*(s(n1)-s(n2))*(s(n1)-s(n2));
      if (__NORM__) value_funcs[func_index] *= CGE4;
      if (func_index+1 == num_funcs) return;
    }

    // G_4^f\G_3^f space:
    for (long i=0; i<4; ++i) {
      func_index     = 41 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      value_funcs[func_index] = s(n1)*s(n1)*s(n2)*s(n2)*s(n3);
      if (__NORM__) value_funcs[func_index] *= CGF4;
      if (func_index+1 == num_funcs) return;
    }
    for (long i=0; i<4; ++i) {
      func_index     = 45 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      value_funcs[func_index] = s(n1)*s(n2)*s(n2)*s(n3)*s(n3);
      if (__NORM__) value_funcs[func_index] *= CGF4;
      if (func_index+1 == num_funcs) return;
    }
    for (long i=0; i<4; ++i) {
      func_index     = 49 + i;
      n1 = f2v[i][0]; n2 = f2v[i][1], n3 = f2v[i][2];
      value_funcs[func_index] = s(n1)*s(n1)*s(n2)*s(n3)*s(n3);
      if (__NORM__) value_funcs[func_index] *= CGF4;
      if (func_index+1 == num_funcs) return;
    }

    // G_4^v\G_3^v space:
    func_index = 53;
    value_funcs[func_index] = s(0)*s(0)*s(1)*s(2)*s(3);
    if (__NORM__) value_funcs[func_index] *= CGV4;
    if (func_index+1 == num_funcs) return;
    func_index = 54;
    value_funcs[func_index] = s(1)*s(1)*s(2)*s(3)*s(0);
    if (__NORM__) value_funcs[func_index] *= CGV4;
    if (func_index+1 == num_funcs) return;
    func_index = 55;
    value_funcs[func_index] = s(2)*s(2)*s(3)*s(0)*s(1);
    if (__NORM__) value_funcs[func_index] *= CGV4;
    if (func_index+1 == num_funcs) return;
}


void face_func_point(long local_face, nym::Vector<double,4> &s,
                     long num_funcs, const nym::Vector<nym::Vector<double,3>,4> &grads,
                     std::vector<nym::Vector<double,3> > &value_funcs, std::vector<double> &value_div,
                     nym::Vector<double,3> &normal, std::vector<bool> &g)
{
  value_funcs.resize(num_funcs);
  value_div.resize(num_funcs);
  g.resize(num_funcs);

  long edgens[2], facens[3], faceedges[3];

  // Establish the local elemental edges comprising the face as well as the local face ns:
  for (long i=0; i<3; ++i) faceedges[i] = f2e[local_face][i];
  for (long i=0; i<3; ++i) facens[i] = f2v[local_face][i];

  // Establish the outward (from the element) normal to the face:
  long innern = 3 - local_face;
  normal = -grads(innern); // points toward outward
  normal /= sqrt(dot(normal,normal)); //outwards normal vector

  // ^n cross (grads):
  nym::Vector<nym::Vector<double,3>,4> nc;
  for (long i=0; i<4; ++i) {
    nc(i) = cross(normal,grads(i));
  }

  // dot products of grads and nXgrads
  nym::Matrix<double,4,4> dot_mat;
  for (long i=0; i<4; ++i) {
    for (long j=i; j<4; ++j) {
      dot_mat(i,j) = dot(grads(i),nc(j));
      if (i != j) dot_mat(j,i) = -dot_mat(i,j);
    }
  }

  long func_idx, e_id, n1, n2, n3;

  // W_1^e space: the first 3 vbfs (RWG, edge functions):
  for (long i=0; i<3; ++i) {
    e_id = faceedges[i]; n1 = e2v[e_id][0]; n2 = e2v[e_id][1];
    value_funcs[i] = s(n1)*nc(n2) - s(n2)*nc(n1);
    value_div[i] = dot_mat(n1,n2) - dot_mat(n2,n1);
    if (__NORM__) {
      value_funcs[i] *= CRE1;
      value_div[i] *= CRE1;
    }
    g[i] = false;
    if (i+1 == num_funcs) return; // div ok
  }

  // G_1^e space:
  for (long i=0; i<3; ++i) {
    func_idx = 3 + i;
    e_id = faceedges[i]; n1 = e2v[e_id][0]; n2 = e2v[e_id][1];
    value_funcs[func_idx] = s(n1)*nc(n2) + s(n2)*nc(n1);
    value_div[func_idx] = 0;
    if (__NORM__) {
      value_funcs[func_idx] *= CGE1;
      value_div[func_idx] *= CGE1;
    }
    g[func_idx] = true;
    if (func_idx+1 == num_funcs) return; // div ok
  }

  // R_2^f space:
  func_idx = 6;
  n1 = facens[0]; n2 = facens[1]; n3 = facens[2];
  value_funcs[func_idx] = - 2.0*s(n1)*s(n2)*nc(n3)+s(n2)*s(n3)*nc(n1)+s(n3)*s(n1)*nc(n2);
  value_div[func_idx]   = - 2.0*s(n1)*dot_mat(n2,n3) - 2.0*s(n2)*dot_mat(n1,n3)+s(n2)*dot_mat(n3,n1)+s(n3)*dot_mat(n2,n1)+s(n3)*dot_mat(n1,n2)+s(n1)*dot_mat(n3,n2);
  if (__NORM__) {
    value_funcs[func_idx] *= CRF2;
    value_div[func_idx] *= CRF2;
  }
  g[func_idx] = false;
  if (func_idx +1 == num_funcs) return; // div ok

  func_idx = 7;
  value_funcs[func_idx] = - 2.0*s(n2)*s(n3)*nc(n1)+s(n3)*s(n1)*nc(n2)+s(n1)*s(n2)*nc(n3);
  value_div[func_idx] =  - 2.0*s(n2)*dot_mat(n3,n1) - 2.0*s(n3)*dot_mat(n2,n1)+s(n3)*dot_mat(n1,n2)+s(n1)*dot_mat(n3,n2)+s(n1)*dot_mat(n2,n3)+s(n2)*dot_mat(n1,n3);
  if (__NORM__) {
    value_funcs[func_idx] *= CRF2;
    value_div[func_idx] *= CRF2;
  }
  g[func_idx] = false;
  if (func_idx +1 == num_funcs) return; // div ok

  // G_2^e\G_1^e space:
  for (long i=0; i<3; ++i) {
    func_idx = 8 + i;
    e_id = faceedges[i]; n1 = e2v[e_id][0]; n2 = e2v[e_id][1];
    value_funcs[func_idx] = s(n1)*(s(n1)-2.0*s(n2))*nc(n2) - s(n2)*(s(n2)-2.0*s(n1))*nc(n1);
    value_div[func_idx] = 0.0;
    if (__NORM__) {
      value_funcs[func_idx] *= CGE2;
      value_div[func_idx] *= CGE2;
    }
    g[func_idx] = true;
    if (func_idx+1 == num_funcs) return; // div ok
  }

  // G_2^f space:
  func_idx = 11;
  n1 = facens[0]; n2 = facens[1]; n3 = facens[2];
  value_funcs[func_idx] = s(n2)*s(n3)*nc(n1) + s(n3)*s(n1)*nc(n2) + s(n1)*s(n2)*nc(n3);
  value_div[func_idx] = 0.0;
  if (__NORM__) {
    value_funcs[func_idx] *= CGF2;
    value_div[func_idx] *= CGF2;
  }
  g[func_idx] = true;
  if (func_idx+1 == num_funcs) return; // div ok

  // R_3^f\R_2^f space:, we can simplify this by a loop
  func_idx = 12;
  value_funcs[func_idx] = s(n1) * s(n2) * (s(n1)-s(n2)) * nc(n3);
  value_div[func_idx] = (   2.0*s(n1)*s(n2) - s(n2)*s(n2)) * dot_mat(n1,n3) + ( - 2.0*s(n1)*s(n2) + s(n1)*s(n1)) * dot_mat(n2,n3);
  if (__NORM__) {
    value_funcs[func_idx] *= CRF3;
    value_div[func_idx] *= CRF3;
  }
  g[func_idx] = false;
  if (func_idx+1 == num_funcs) return; // div ok

  func_idx = 13;
  value_funcs[func_idx] = s(n2) * s(n3) * (s(n2)-s(n3)) * nc(n1);
  value_div[func_idx] = (   2.0*s(n2)*s(n3) - s(n3)*s(n3)) * dot_mat(n2,n1) + ( - 2.0*s(n2)*s(n3) + s(n2)*s(n2)) * dot_mat(n3,n1);
  if (__NORM__) {
    value_funcs[func_idx] *= CRF3;
    value_div[func_idx] *= CRF3;
  }
  g[func_idx] = false;
  if (func_idx+1 == num_funcs) return; // div ok

  func_idx = 14;
  value_funcs[func_idx] = s(n3) * s(n1) * (s(n3)-s(n1)) * nc(n2);
  value_div[func_idx] =   (   2.0*s(n3)*s(n1) - s(n1)*s(n1)) * dot_mat(n3,n2) + ( - 2.0*s(n3)*s(n1) + s(n3)*s(n3)) * dot_mat(n1,n2);
  if (__NORM__) {
    value_funcs[func_idx] *= CRF3;
    value_div[func_idx] *= CRF3;
  }
  g[func_idx] = false;
  if (func_idx+1 == num_funcs) return; // div ok

  // G_3^e\G_2^e space:
  for (long i=0; i<3; ++i) {
    func_idx = 15 + i;
    e_id = faceedges[i]; n1 = e2v[e_id][0]; n2 = e2v[e_id][1];
    value_funcs[func_idx] =   (   3.0*s(n1)*s(n1)*s(n2) + s(n2)*s(n2)*s(n2) - 4.0*s(n1)*s(n2)*s(n2) ) * nc(n1)
                              + (   3.0*s(n2)*s(n2)*s(n1) + s(n1)*s(n1)*s(n1) - 4.0*s(n2)*s(n1)*s(n1) ) * nc(n2);
    value_div[func_idx] = 0.0;
    if (__NORM__) {
      value_funcs[func_idx] *= CGE3;
      value_div[func_idx] *= CGE3;
    }
    g[func_idx] = true;
    if (func_idx+1 == num_funcs) return; // div ok
  }

  // G_3^f\G_2^f space:
  func_idx = 18;
  n1 = facens[0]; n2 = facens[1]; n3 = facens[2];
  value_funcs[func_idx]  =   ( 2.0*s(n1)*s(n2)*s(n3) - s(n3)*s(n2)*s(n2) ) * nc(n1)
                             - ( 2.0*s(n1)*s(n2)*s(n3) - s(n3)*s(n1)*s(n1) ) * nc(n2)
                             + ( s(n2)*s(n1)*s(n1) - s(n1)*s(n2)*s(n2) ) * nc(n3);
  value_div[func_idx] = 0.0;
  if (__NORM__) {
    value_funcs[func_idx] *= CGF3;
    value_div[func_idx] *= CGF3;
  }
  g[func_idx] = true;
  if (func_idx+1 == num_funcs) return; // div ok

  func_idx = 19;
  value_funcs[func_idx] =  ( 2.0*s(n2)*s(n3)*s(n1) - s(n1)*s(n3)*s(n3) )*nc(n2)
                           -( 2.0*s(n2)*s(n3)*s(n1) - s(n1)*s(n2)*s(n2) )*nc(n3)
                           +( s(n3)*s(n2)*s(n2) - s(n2)*s(n3)*s(n3) )*nc(n1);
  value_div[func_idx] = 0.0;
  if (__NORM__) {
    value_funcs[func_idx] *= CGF3;
    value_div[func_idx] *= CGF3;
  }
  g[func_idx] = true;
  if (func_idx+1 == num_funcs) return; // div ok

  // R_4^f\R_3^f space:, we can optimize this by a loop
  func_idx = 20;
  value_funcs[func_idx] = s(n1)*s(n2)*(s(n1)-s(n2))*(s(n1)-s(n2)) * nc(n3);
  value_div[func_idx] =   (   3.0*s(n2)*s(n1)*s(n1) + s(n2)*s(n2)*s(n2) - 4.0*s(n1)*s(n2)*s(n2) ) * dot_mat(n1,n3)
                          + (   3.0*s(n1)*s(n2)*s(n2) + s(n1)*s(n1)*s(n1)  - 4.0*s(n2)*s(n1)*s(n1) ) * dot_mat(n2,n3);
  if (__NORM__) {
    value_funcs[func_idx] *= CRF4;
    value_div[func_idx] *= CRF4;
  }
  g[func_idx] = false;
  if (func_idx+1 == num_funcs) return; // div ok

  func_idx = 21;
  value_funcs[func_idx] = s(n2)*s(n3)*(s(n2)-s(n3))*(s(n2)-s(n3)) * nc(n1);
  value_div[func_idx] =   (   3.0*s(n3)*s(n2)*s(n2) + s(n3)*s(n3)*s(n3) - 4.0*s(n2)*s(n3)*s(n3) ) * dot_mat(n2,n1)
                          + (   3.0*s(n2)*s(n3)*s(n3) + s(n2)*s(n2)*s(n2) - 4.0*s(n3)*s(n2)*s(n2) ) * dot_mat(n3,n1);
  if (__NORM__) {
    value_funcs[func_idx] *= CRF4;
    value_div[func_idx] *= CRF4;
  }
  g[func_idx] = false;
  if (func_idx+1 == num_funcs) return; // div ok

  func_idx = 22;
  value_funcs[func_idx] = s(n3)*s(n1)*(s(n3)-s(n1))*(s(n3)-s(n1)) * nc(n2);
  value_div[func_idx] =   (   3.0*s(n1)*s(n3)*s(n3) + s(n1)*s(n1)*s(n1) - 4.0*s(n3)*s(n1)*s(n1) ) * dot_mat(n3,n2)
                          + (   3.0*s(n3)*s(n1)*s(n1) + s(n3)*s(n3)*s(n3) - 4.0*s(n1)*s(n3)*s(n3) ) * dot_mat(n1,n2);
  if (__NORM__) {
    value_funcs[func_idx] *= CRF4;
    value_div[func_idx] *= CRF4;
  }
  g[func_idx] = false;
  if (func_idx+1 == num_funcs) return; // div ok

  func_idx = 23;
  value_funcs[func_idx] = s(n1)*s(n2)*s(n3)*(s(n1)-s(n2)) * nc(n3) + s(n2)*s(n3)*s(n1)*(s(n2)-s(n3)) * nc(n1) + s(n3)*s(n1)*s(n2)*(s(n3)-s(n1)) * nc(n2);
  value_div[func_idx] =  ( 2.0*s(n1)*s(n2)*s(n3)-s(n3)*s(n2)*s(n2))*dot_mat(n1,n3)
                         +(-2.0*s(n1)*s(n2)*s(n3)+s(n3)*s(n1)*s(n1))*dot_mat(n2,n3)
                         +( 2.0*s(n2)*s(n3)*s(n1)-s(n1)*s(n3)*s(n3))*dot_mat(n2,n1)
                         +(-2.0*s(n2)*s(n3)*s(n1)+s(n1)*s(n2)*s(n2))*dot_mat(n3,n1)
                         +( 2.0*s(n3)*s(n1)*s(n2)-s(n2)*s(n1)*s(n1))*dot_mat(n3,n2)
                         +(-2.0*s(n3)*s(n1)*s(n2)+s(n2)*s(n3)*s(n3))*dot_mat(n1,n2);
  if (__NORM__) {
    value_funcs[func_idx] *= CRF4;
    value_div[func_idx] *= CRF4;
  }
  g[func_idx] = false;
  if (func_idx+1 == num_funcs) return; // div ok

  // G_4^e\G_3^e space:
  for (long i=0; i<3; ++i) {
    func_idx = 24 + i;
    e_id = faceedges[i]; n1 = e2v[e_id][0]; n2 = e2v[e_id][1];
    value_funcs[func_idx] =(-s(n2)*s(n2)*s(n2)*s(n2)+6*s(n1)*s(n2)*s(n2)*s(n2)-9*s(n1)*s(n1)*s(n2)*s(n2)+4*s(n1)*s(n1)*s(n1)*s(n2))*nc(n1)
                           + ( s(n1)*s(n1)*s(n1)*s(n1)-6*s(n2)*s(n1)*s(n1)*s(n1)+9*s(n2)*s(n2)*s(n1)*s(n1)-4*s(n2)*s(n2)*s(n2)*s(n1))*nc(n2);
    value_div[func_idx] = 0.0;
    if (__NORM__) {
      value_funcs[func_idx] *= CGE4;
      value_div[func_idx] *= CGE4;
    }
    g[func_idx] = true;
    if (func_idx+1 == num_funcs) return;
  }

  // Evaluate G_4^f\G_3^f space:, we can optimize this by a loop
  func_idx     = 27;
  n1 = facens[0]; n2 = facens[1]; n3 = facens[2];
  value_funcs[func_idx] = 2.0*s(n1)*s(n2)*s(n2)*s(n3)*nc(n1) + 2.0*s(n2)*s(n1)*s(n1)*s(n3)*nc(n2) + s(n1)*s(n1)*s(n2)*s(n2)*nc(n3);
  value_div[func_idx] = 0.0;
  if (__NORM__) {
    value_funcs[func_idx] *= CGF4;
    value_div[func_idx] *= CGF4;
  }
  g[func_idx] = true;
  if (func_idx+1 == num_funcs) return;

  func_idx     = 28;
  value_funcs[func_idx] = 2.0*s(n2)*s(n3)*s(n3)*s(n1)*nc(n2) + 2.0*s(n3)*s(n2)*s(n2)*s(n1)*nc(n3) + s(n2)*s(n2)*s(n3)*s(n3)*nc(n1);
  value_div[func_idx] = 0.0;
  if (__NORM__) {
    value_funcs[func_idx] *= CGF4;
    value_div[func_idx] *= CGF4;
  }
  g[func_idx] = true;
  if (func_idx+1 == num_funcs) return;

  func_idx     = 29;
  value_funcs[func_idx] = 2.0*s(n3)*s(n1)*s(n1)*s(n2)*nc(n3) + 2.0*s(n1)*s(n3)*s(n3)*s(n2)*nc(n1) + s(n3)*s(n3)*s(n1)*s(n1)*nc(n2);
  value_div[func_idx] = 0.0;
  if (__NORM__) {
    value_funcs[func_idx] *= CGF4;
    value_div[func_idx] *= CGF4;
  }
  g[func_idx] = true;
  if (func_idx+1 == num_funcs) return;
}


void face_func_point(long opt, long local_face, nym::Vector<double,4> &s,
                     long num_funcs, const nym::Vector<nym::Vector<double,3>,4> &grads,
                     std::vector<nym::Vector<double,3> > &value_funcs, std::vector<double> &value_div,
                     nym::Vector<double,3> &normal)
{
  value_funcs.resize(num_funcs);
  value_div.resize(num_funcs);

  long edgens[2], facens[3], faceedges[3];

  // Establish the local elemental edges comprising the face as well as the local face ns:
  for (long i=0; i<3; ++i) faceedges[i] = f2e[local_face][i];
  for (long i=0; i<3; ++i) facens[i]    = f2v[local_face][i];

  // Establish the outward (from the element) normal to the face:
  long innern = 3 - local_face;
  normal = - grads(innern); // points toward outward
  normal /= sqrt(dot(normal,normal)); //outwards normal vector

  // ^n cross (grads):
  nym::Vector<nym::Vector<double,3>,4> nc;
  for (long i=0; i<4; ++i) {
    nc(i) = cross(normal,grads(i));
  }

  // dot products of grads and nXgrads
  nym::Matrix<double,4,4> dot_mat;
  for (long i=0; i<4; ++i) {
    for (long j=i; j<4; ++j) {
      dot_mat(i,j) = dot(grads(i),nc(j));
      if (i != j) dot_mat(j,i) = -dot_mat(i,j);
    }
  }

  long func_idx, e_id, n1, n2, n3;

  if (opt == 0) // rot
  {
    // W_1^e space: the first 3 vbfs (RWG, edge functions):
    for (long i=0; i<3; ++i) {
      e_id = faceedges[i]; n1 = e2v[e_id][0]; n2 = e2v[e_id][1];
      value_funcs[i] = s(n1)*nc(n2) - s(n2)*nc(n1);
      value_div[i] = dot_mat(n1,n2) - dot_mat(n2,n1);
      if (__NORM__) {
        value_funcs[i] *= CRE1;
        value_div[i] *= CRE1;
      }
      if (i+1 == num_funcs) return; // div ok
    }

    // R_2^f space:
    func_idx = 3;
    n1 = facens[0]; n2 = facens[1]; n3 = facens[2];
    value_funcs[func_idx] = - 2.0*s(n1)*s(n2)*nc(n3)+s(n2)*s(n3)*nc(n1)+s(n3)*s(n1)*nc(n2);
    value_div[func_idx]   = - 2.0*s(n1)*dot_mat(n2,n3) - 2.0*s(n2)*dot_mat(n1,n3)+s(n2)*dot_mat(n3,n1)+s(n3)*dot_mat(n2,n1)+s(n3)*dot_mat(n1,n2)+s(n1)*dot_mat(n3,n2);
    if (__NORM__) {
      value_funcs[func_idx] *= CRF2;
      value_div[func_idx] *= CRF2;
    }
    if (func_idx +1 == num_funcs) return; // div ok

    func_idx = 4;
    value_funcs[func_idx] = - 2.0*s(n2)*s(n3)*nc(n1)+s(n3)*s(n1)*nc(n2)+s(n1)*s(n2)*nc(n3);
    value_div[func_idx] =  - 2.0*s(n2)*dot_mat(n3,n1) - 2.0*s(n3)*dot_mat(n2,n1)+s(n3)*dot_mat(n1,n2)+s(n1)*dot_mat(n3,n2)+s(n1)*dot_mat(n2,n3)+s(n2)*dot_mat(n1,n3);
    if (__NORM__) {
      value_funcs[func_idx] *= CRF2;
      value_div[func_idx] *= CRF2;
    }
    if (func_idx +1 == num_funcs) return; // div ok

    // R_3^f\R_2^f space:, we can simplify this by a loop
    func_idx = 5;
    value_funcs[func_idx] = s(n1) * s(n2) * (s(n1)-s(n2)) * nc(n3);
    value_div[func_idx] = (   2.0*s(n1)*s(n2) - s(n2)*s(n2)) * dot_mat(n1,n3) + ( - 2.0*s(n1)*s(n2) + s(n1)*s(n1)) * dot_mat(n2,n3);
    if (__NORM__) {
      value_funcs[func_idx] *= CRF3;
      value_div[func_idx] *= CRF3;
    }
    if (func_idx+1 == num_funcs) return; // div ok

    func_idx = 6;
    value_funcs[func_idx] = s(n2) * s(n3) * (s(n2)-s(n3)) * nc(n1);
    value_div[func_idx] = (   2.0*s(n2)*s(n3) - s(n3)*s(n3)) * dot_mat(n2,n1) + ( - 2.0*s(n2)*s(n3) + s(n2)*s(n2)) * dot_mat(n3,n1);
    if (__NORM__) {
      value_funcs[func_idx] *= CRF3;
      value_div[func_idx] *= CRF3;
    }
    if (func_idx+1 == num_funcs) return; // div ok

    func_idx = 7;
    value_funcs[func_idx] = s(n3) * s(n1) * (s(n3)-s(n1)) * nc(n2);
    value_div[func_idx] =   (   2.0*s(n3)*s(n1) - s(n1)*s(n1)) * dot_mat(n3,n2) + ( - 2.0*s(n3)*s(n1) + s(n3)*s(n3)) * dot_mat(n1,n2);
    if (__NORM__) {
      value_funcs[func_idx] *= CRF3;
      value_div[func_idx] *= CRF3;
    }
    if (func_idx+1 == num_funcs) return; // div ok

    // R_4^f\R_3^f space:, we can optimize this by a loop
    func_idx = 8;
    value_funcs[func_idx] = s(n1)*s(n2)*(s(n1)-s(n2))*(s(n1)-s(n2)) * nc(n3);
    value_div[func_idx] =   (   3.0*s(n2)*s(n1)*s(n1) + s(n2)*s(n2)*s(n2) - 4.0*s(n1)*s(n2)*s(n2) ) * dot_mat(n1,n3)
                            + (   3.0*s(n1)*s(n2)*s(n2) + s(n1)*s(n1)*s(n1)  - 4.0*s(n2)*s(n1)*s(n1) ) * dot_mat(n2,n3);
    if (__NORM__) {
      value_funcs[func_idx] *= CRF4;
      value_div[func_idx] *= CRF4;
    }
    if (func_idx+1 == num_funcs) return; // div ok

    func_idx = 9;
    value_funcs[func_idx] = s(n2)*s(n3)*(s(n2)-s(n3))*(s(n2)-s(n3)) * nc(n1);
    value_div[func_idx] =   (   3.0*s(n3)*s(n2)*s(n2) + s(n3)*s(n3)*s(n3) - 4.0*s(n2)*s(n3)*s(n3) ) * dot_mat(n2,n1)
                            + (   3.0*s(n2)*s(n3)*s(n3) + s(n2)*s(n2)*s(n2) - 4.0*s(n3)*s(n2)*s(n2) ) * dot_mat(n3,n1);
    if (__NORM__) {
      value_funcs[func_idx] *= CRF4;
      value_div[func_idx] *= CRF4;
    }
    if (func_idx+1 == num_funcs) return; // div ok

    func_idx = 10;
    value_funcs[func_idx] = s(n3)*s(n1)*(s(n3)-s(n1))*(s(n3)-s(n1)) * nc(n2);
    value_div[func_idx] =   (   3.0*s(n1)*s(n3)*s(n3) + s(n1)*s(n1)*s(n1) - 4.0*s(n3)*s(n1)*s(n1) ) * dot_mat(n3,n2)
                            + (   3.0*s(n3)*s(n1)*s(n1) + s(n3)*s(n3)*s(n3) - 4.0*s(n1)*s(n3)*s(n3) ) * dot_mat(n1,n2);
    if (__NORM__) {
      value_funcs[func_idx] *= CRF4;
      value_div[func_idx] *= CRF4;
    }
    if (func_idx+1 == num_funcs) return; // div ok

    func_idx = 11;
    value_funcs[func_idx] = s(n1)*s(n2)*s(n3)*(s(n1)-s(n2)) * nc(n3) + s(n2)*s(n3)*s(n1)*(s(n2)-s(n3)) * nc(n1) + s(n3)*s(n1)*s(n2)*(s(n3)-s(n1)) * nc(n2);
    value_div[func_idx] =  ( 2.0*s(n1)*s(n2)*s(n3)-s(n3)*s(n2)*s(n2))*dot_mat(n1,n3)
                           +(-2.0*s(n1)*s(n2)*s(n3)+s(n3)*s(n1)*s(n1))*dot_mat(n2,n3)
                           +( 2.0*s(n2)*s(n3)*s(n1)-s(n1)*s(n3)*s(n3))*dot_mat(n2,n1)
                           +(-2.0*s(n2)*s(n3)*s(n1)+s(n1)*s(n2)*s(n2))*dot_mat(n3,n1)
                           +( 2.0*s(n3)*s(n1)*s(n2)-s(n2)*s(n1)*s(n1))*dot_mat(n3,n2)
                           +(-2.0*s(n3)*s(n1)*s(n2)+s(n2)*s(n3)*s(n3))*dot_mat(n1,n2);
    if (__NORM__) {
      value_funcs[func_idx] *= CRF4;
      value_div[func_idx] *= CRF4;
    }
    if (func_idx+1 == num_funcs) return; // div ok
  }

  else // grad
  {
    // grad N:
    for (long i=0; i<3; ++i) {
      value_funcs[i] = nc(facens[i]);
      value_div[i]   = s(facens[i]);
      if (i+1 == num_funcs) return; // div ok
    }

    // G_1^e space:
    for (long i=0; i<3; ++i) {
      func_idx = 3 + i;
      e_id = faceedges[i]; n1 = e2v[e_id][0]; n2 = e2v[e_id][1];
      value_funcs[func_idx] = s(n1)*nc(n2) + s(n2)*nc(n1);
      value_div[func_idx]   = s(n1)*s(n2);
      if (__NORM__) {
        value_funcs[func_idx] *= CGE1;
        value_div[func_idx] *= CGE1;
      }
      if (func_idx+1 == num_funcs) return; // div ok
    }

    // G_2^e\G_1^e space:
    for (long i=0; i<3; ++i) {
      func_idx = 6 + i;
      e_id = faceedges[i]; n1 = e2v[e_id][0]; n2 = e2v[e_id][1];
      value_funcs[func_idx] = s(n1)*(s(n1)-2.0*s(n2))*nc(n2) - s(n2)*(s(n2)-2.0*s(n1))*nc(n1);
      value_div[func_idx]   = s(n1)*s(n2)*(s(n1)-s(n2));
      if (__NORM__) {
        value_funcs[func_idx] *= CGE2;
        value_div[func_idx] *= CGE2;
      }
      if (func_idx+1 == num_funcs) return; // div ok
    }

    // G_2^f space:
    func_idx = 9;
    n1 = facens[0]; n2 = facens[1]; n3 = facens[2];
    value_funcs[func_idx] = s(n2)*s(n3)*nc(n1) + s(n3)*s(n1)*nc(n2) + s(n1)*s(n2)*nc(n3);
    value_div[func_idx]   = s(n1)*s(n2)*s(n3);
    if (__NORM__) {
      value_funcs[func_idx] *= CGF2;
      value_div[func_idx] *= CGF2;
    }
    if (func_idx+1 == num_funcs) return; // div ok

    // G_3^e\G_2^e space:
    for (long i=0; i<3; ++i) {
      func_idx = 10 + i;
      e_id = faceedges[i]; n1 = e2v[e_id][0]; n2 = e2v[e_id][1];
      value_funcs[func_idx] =   (   3.0*s(n1)*s(n1)*s(n2) + s(n2)*s(n2)*s(n2) - 4.0*s(n1)*s(n2)*s(n2) ) * nc(n1)
                              + (   3.0*s(n2)*s(n2)*s(n1) + s(n1)*s(n1)*s(n1) - 4.0*s(n2)*s(n1)*s(n1) ) * nc(n2);
      value_div[func_idx]   = s(n1)*s(n2)*(s(n1)-s(n2))*(s(n1)-s(n2));
      if (__NORM__) {
        value_funcs[func_idx] *= CGE3;
        value_div[func_idx] *= CGE3;
      }
      if (func_idx+1 == num_funcs) return; // div ok
    }

    // G_3^f\G_2^f space:
    func_idx = 13;
    n1 = facens[0]; n2 = facens[1]; n3 = facens[2];
    value_funcs[func_idx] =   ( 2.0*s(n1)*s(n2)*s(n3) - s(n3)*s(n2)*s(n2) ) * nc(n1)
                            - ( 2.0*s(n1)*s(n2)*s(n3) - s(n3)*s(n1)*s(n1) ) * nc(n2)
                            + ( s(n2)*s(n1)*s(n1) - s(n1)*s(n2)*s(n2) ) * nc(n3);
    value_div[func_idx]   = s(n1)*s(n2)*s(n3)*(s(n1)-s(n2));
    if (__NORM__) {
      value_funcs[func_idx] *= CGF3;
      value_div[func_idx] *= CGF3;
    }
    if (func_idx+1 == num_funcs) return; // div ok

    func_idx = 14;
    value_funcs[func_idx] =  ( 2.0*s(n2)*s(n3)*s(n1) - s(n1)*s(n3)*s(n3) )*nc(n2)
                            -( 2.0*s(n2)*s(n3)*s(n1) - s(n1)*s(n2)*s(n2) )*nc(n3)
                            +( s(n3)*s(n2)*s(n2) - s(n2)*s(n3)*s(n3) )*nc(n1);
    value_div[func_idx]   = s(n1)*s(n2)*s(n3)*(s(n2)-s(n3));
    if (__NORM__) {
      value_funcs[func_idx] *= CGF3;
      value_div[func_idx] *= CGF3;
    }
    if (func_idx+1 == num_funcs) return; // div ok

    // G_4^e\G_3^e space:
    for (long i=0; i<3; ++i) {
      func_idx = 15 + i;
      e_id = faceedges[i]; n1 = e2v[e_id][0]; n2 = e2v[e_id][1];
      value_funcs[func_idx] =  (-s(n2)*s(n2)*s(n2)*s(n2)+6*s(n1)*s(n2)*s(n2)*s(n2)-9*s(n1)*s(n1)*s(n2)*s(n2)+4*s(n1)*s(n1)*s(n1)*s(n2))*nc(n1)
                             + ( s(n1)*s(n1)*s(n1)*s(n1)-6*s(n2)*s(n1)*s(n1)*s(n1)+9*s(n2)*s(n2)*s(n1)*s(n1)-4*s(n2)*s(n2)*s(n2)*s(n1))*nc(n2);
      value_div[func_idx]   = s(n1)*s(n2)*(s(n1)-s(n2))*(s(n1)-s(n2))*(s(n1)-s(n2));
      if (__NORM__) {
        value_funcs[func_idx] *= CGE4;
        value_div[func_idx] *= CGE4;
      }
      if (func_idx+1 == num_funcs) return;
    }

    // Evaluate G_4^f\G_3^f space:, we can optimize this by a loop
    func_idx     = 18;
    n1 = facens[0]; n2 = facens[1]; n3 = facens[2];
    value_funcs[func_idx] = 2.0*s(n1)*s(n2)*s(n2)*s(n3)*nc(n1) + 2.0*s(n2)*s(n1)*s(n1)*s(n3)*nc(n2) + s(n1)*s(n1)*s(n2)*s(n2)*nc(n3);
    value_div[func_idx]   = s(n1)*s(n1)*s(n2)*s(n2)*s(n3);
    if (__NORM__) {
      value_funcs[func_idx] *= CGF4;
      value_div[func_idx] *= CGF4;
    }
    if (func_idx+1 == num_funcs) return;

    func_idx     = 19;
    value_funcs[func_idx] = 2.0*s(n2)*s(n3)*s(n3)*s(n1)*nc(n2) + 2.0*s(n3)*s(n2)*s(n2)*s(n1)*nc(n3) + s(n2)*s(n2)*s(n3)*s(n3)*nc(n1);
    value_div[func_idx]   = s(n1)*s(n2)*s(n2)*s(n3)*s(n3);
    if (__NORM__) {
      value_funcs[func_idx] *= CGF4;
      value_div[func_idx] *= CGF4;
    }
    if (func_idx+1 == num_funcs) return;

    func_idx     = 20;
    value_funcs[func_idx] = 2.0*s(n3)*s(n1)*s(n1)*s(n2)*nc(n3) + 2.0*s(n1)*s(n3)*s(n3)*s(n2)*nc(n1) + s(n3)*s(n3)*s(n1)*s(n1)*nc(n2);
    value_div[func_idx]   = s(n1)*s(n1)*s(n2)*s(n3)*s(n3);
    if (__NORM__) {
      value_funcs[func_idx] *= CGF4;
      value_div[func_idx] *= CGF4;
    }
    if (func_idx+1 == num_funcs) return;
  }

}


void face_n_dot_func_point(long local_face, nym::Vector<double,4> &s,
                           long num_funcs, const nym::Vector<nym::Vector<double,3>,4> &grads,
                           std::vector<double> &value_ndotN, nym::Vector<double,3> &normal)
{
  value_ndotN.resize(num_funcs);

  long edgens[2], facens[3], faceedges[3];

  // Establish the local elemental edges comprising the face as well as the local face ns:
  for (long i=0; i<3; ++i) faceedges[i] = f2e[local_face][i];
  for (long i=0; i<3; ++i) facens[i] = f2v[local_face][i];

  // Establish the outward (from the element) normal to the face:
  long innern = 3 - local_face;
  normal = -grads(innern); // points toward outward
  normal /= sqrt(dot(normal,normal)); //outwards normal vector

  // ^n dot (grads):
  nym::Vector<double,4> nc;
  for (long i=0; i<4; ++i) {
    nc(i) = dot(normal,grads(i));
  }

  long func_idx, e_id, n1, n2, n3;

  // W_1^e space: the first 3 vbfs (RWG, edge functions):
  for (long i=0; i<3; ++i) {
    e_id = faceedges[i]; n1 = e2v[e_id][0]; n2 = e2v[e_id][1];
    value_ndotN[i] = s(n1)*nc(n2) - s(n2)*nc(n1);
    if (__NORM__) {
      value_ndotN[i] *= CRE1;
    }
    if (i+1 == num_funcs) return; // div ok
  }

  // G_1^e space:
  for (long i=0; i<3; ++i) {
    func_idx = 3 + i;
    e_id = faceedges[i]; n1 = e2v[e_id][0]; n2 = e2v[e_id][1];
    value_ndotN[func_idx] = s(n1)*nc(n2) + s(n2)*nc(n1);
    if (__NORM__) {
      value_ndotN[func_idx] *= CGE1;
    }
    if (func_idx+1 == num_funcs) return; // div ok
  }

  // R_2^f space:
  func_idx = 6;
  n1 = facens[0]; n2 = facens[1]; n3 = facens[2];
  value_ndotN[func_idx] = - 2.0*s(n1)*s(n2)*nc(n3)+s(n2)*s(n3)*nc(n1)+s(n3)*s(n1)*nc(n2);
  if (__NORM__) {
    value_ndotN[func_idx] *= CRF2;
  }
  if (func_idx +1 == num_funcs) return; // div ok

  func_idx = 7;
  value_ndotN[func_idx] = - 2.0*s(n2)*s(n3)*nc(n1)+s(n3)*s(n1)*nc(n2)+s(n1)*s(n2)*nc(n3);
  if (__NORM__) {
    value_ndotN[func_idx] *= CRF2;
  }
  if (func_idx +1 == num_funcs) return; // div ok

  // G_2^e\G_1^e space:
  for (long i=0; i<3; ++i) {
    func_idx = 8 + i;
    e_id = faceedges[i]; n1 = e2v[e_id][0]; n2 = e2v[e_id][1];
    value_ndotN[func_idx] = s(n1)*(s(n1)-2.0*s(n2))*nc(n2) - s(n2)*(s(n2)-2.0*s(n1))*nc(n1);
    if (__NORM__) {
      value_ndotN[func_idx] *= CGE2;
    }
    if (func_idx+1 == num_funcs) return; // div ok
  }

  // G_2^f space:
  func_idx = 11;
  n1 = facens[0]; n2 = facens[1]; n3 = facens[2];
  value_ndotN[func_idx] = s(n2)*s(n3)*nc(n1) + s(n3)*s(n1)*nc(n2) + s(n1)*s(n2)*nc(n3);
  if (__NORM__) {
    value_ndotN[func_idx] *= CGF2;
  }
  if (func_idx+1 == num_funcs) return; // div ok

  // R_3^f\R_2^f space:, we can simplify this by a loop
  func_idx = 12;
  value_ndotN[func_idx] = s(n1) * s(n2) * (s(n1)-s(n2)) * nc(n3);
  if (__NORM__) {
    value_ndotN[func_idx] *= CRF3;
  }
  if (func_idx+1 == num_funcs) return; // div ok

  func_idx = 13;
  value_ndotN[func_idx] = s(n2) * s(n3) * (s(n2)-s(n3)) * nc(n1);
  if (__NORM__) {
    value_ndotN[func_idx] *= CRF3;
  }
  if (func_idx+1 == num_funcs) return; // div ok

  func_idx = 14;
  value_ndotN[func_idx] = s(n3) * s(n1) * (s(n3)-s(n1)) * nc(n2);
  if (__NORM__) {
    value_ndotN[func_idx] *= CRF3;
  }
  if (func_idx+1 == num_funcs) return; // div ok

  // G_3^e\G_2^e space:
  for (long i=0; i<3; ++i) {
    func_idx = 15 + i;
    e_id = faceedges[i]; n1 = e2v[e_id][0]; n2 = e2v[e_id][1];
    value_ndotN[func_idx] =   (   3.0*s(n1)*s(n1)*s(n2) + s(n2)*s(n2)*s(n2) - 4.0*s(n1)*s(n2)*s(n2) ) * nc(n1)
                              + (   3.0*s(n2)*s(n2)*s(n1) + s(n1)*s(n1)*s(n1) - 4.0*s(n2)*s(n1)*s(n1) ) * nc(n2);
    if (__NORM__) {
      value_ndotN[func_idx] *= CGE3;
    }
    if (func_idx+1 == num_funcs) return; // div ok
  }

  // G_3^f\G_2^f space:
  func_idx = 18;
  n1 = facens[0]; n2 = facens[1]; n3 = facens[2];
  value_ndotN[func_idx]  =   ( 2.0*s(n1)*s(n2)*s(n3) - s(n3)*s(n2)*s(n2) ) * nc(n1)
                             - ( 2.0*s(n1)*s(n2)*s(n3) - s(n3)*s(n1)*s(n1) ) * nc(n2)
                             + ( s(n2)*s(n1)*s(n1) - s(n1)*s(n2)*s(n2) ) * nc(n3);
  if (__NORM__) {
    value_ndotN[func_idx] *= CGF3;
  }
  if (func_idx+1 == num_funcs) return; // div ok

  func_idx = 19;
  value_ndotN[func_idx] =  ( 2.0*s(n2)*s(n3)*s(n1) - s(n1)*s(n3)*s(n3) )*nc(n2)
                           -( 2.0*s(n2)*s(n3)*s(n1) - s(n1)*s(n2)*s(n2) )*nc(n3)
                           +( s(n3)*s(n2)*s(n2) - s(n2)*s(n3)*s(n3) )*nc(n1);
  if (__NORM__) {
    value_ndotN[func_idx] *= CGF3;
  }
  if (func_idx+1 == num_funcs) return; // div ok

  // R_4^f\R_3^f space:, we can optimize this by a loop
  func_idx = 20;
  value_ndotN[func_idx] = s(n1)*s(n2)*(s(n1)-s(n2))*(s(n1)-s(n2)) * nc(n3);
  if (__NORM__) {
    value_ndotN[func_idx] *= CRF4;
  }
  if (func_idx+1 == num_funcs) return; // div ok

  func_idx = 21;
  value_ndotN[func_idx] = s(n2)*s(n3)*(s(n2)-s(n3))*(s(n2)-s(n3)) * nc(n1);
  if (__NORM__) {
    value_ndotN[func_idx] *= CRF4;
  }
  if (func_idx+1 == num_funcs) return; // div ok

  func_idx = 22;
  value_ndotN[func_idx] = s(n3)*s(n1)*(s(n3)-s(n1))*(s(n3)-s(n1)) * nc(n2);
  if (__NORM__) {
    value_ndotN[func_idx] *= CRF4;
  }
  if (func_idx+1 == num_funcs) return; // div ok

  func_idx = 23;
  value_ndotN[func_idx] = s(n1)*s(n2)*s(n3)*(s(n1)-s(n2)) * nc(n3) + s(n2)*s(n3)*s(n1)*(s(n2)-s(n3)) * nc(n1) + s(n3)*s(n1)*s(n2)*(s(n3)-s(n1)) * nc(n2);
  if (__NORM__) {
    value_ndotN[func_idx] *= CRF4;
  }
  if (func_idx+1 == num_funcs) return; // div ok

  // G_4^e\G_3^e space:
  for (long i=0; i<3; ++i) {
    func_idx = 24 + i;
    e_id = faceedges[i]; n1 = e2v[e_id][0]; n2 = e2v[e_id][1];
    value_ndotN[func_idx] =(-s(n2)*s(n2)*s(n2)*s(n2)+6*s(n1)*s(n2)*s(n2)*s(n2)-9*s(n1)*s(n1)*s(n2)*s(n2)+4*s(n1)*s(n1)*s(n1)*s(n2))*nc(n1)
                           + ( s(n1)*s(n1)*s(n1)*s(n1)-6*s(n2)*s(n1)*s(n1)*s(n1)+9*s(n2)*s(n2)*s(n1)*s(n1)-4*s(n2)*s(n2)*s(n2)*s(n1))*nc(n2);
    if (__NORM__) {
      value_ndotN[func_idx] *= CGE4;
    }
    if (func_idx+1 == num_funcs) return;
  }

  // Evaluate G_4^f\G_3^f space:, we can optimize this by a loop
  func_idx     = 27;
  n1 = facens[0]; n2 = facens[1]; n3 = facens[2];
  value_ndotN[func_idx] = 2.0*s(n1)*s(n2)*s(n2)*s(n3)*nc(n1) + 2.0*s(n2)*s(n1)*s(n1)*s(n3)*nc(n2) + s(n1)*s(n1)*s(n2)*s(n2)*nc(n3);
  if (__NORM__) {
    value_ndotN[func_idx] *= CGF4;
  }
  if (func_idx+1 == num_funcs) return;

  func_idx     = 28;
  value_ndotN[func_idx] = 2.0*s(n2)*s(n3)*s(n3)*s(n1)*nc(n2) + 2.0*s(n3)*s(n2)*s(n2)*s(n1)*nc(n3) + s(n2)*s(n2)*s(n3)*s(n3)*nc(n1);
  if (__NORM__) {
    value_ndotN[func_idx] *= CGF4;
  }
  if (func_idx+1 == num_funcs) return;

  func_idx     = 29;
  value_ndotN[func_idx] = 2.0*s(n3)*s(n1)*s(n1)*s(n2)*nc(n3) + 2.0*s(n1)*s(n3)*s(n3)*s(n2)*nc(n1) + s(n3)*s(n3)*s(n1)*s(n1)*nc(n2);
  if (__NORM__) {
    value_ndotN[func_idx] *= CGF4;
  }
  if (func_idx+1 == num_funcs) return;
}

