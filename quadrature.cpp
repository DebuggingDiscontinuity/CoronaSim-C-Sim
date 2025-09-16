#include "quadrature.h"




void
GaussLegendre(int nIpt, std::vector<double> &qrIpt, std::vector<double> &qwIpt)
{
  qrIpt.resize(nIpt);
  qwIpt.resize(nIpt);

  int m, j, i;
  double EPStmp = 1.0e-16;
  double z1, z, xm, xl, pp, p3, p2, p1;

  m=(nIpt+1)/2;
  xm=0.5;
  xl=0.5;

  // Loop over the desired roots.
  for (i = 1; i <= m; i++)
  {
    z = std::cos(M_PI*(i-0.25)/(nIpt+0.5));

    // Starting with the above approximation to the "i":th root, we enter
    // the main loop of refinement by Newton's method
    do
    {
      p1 = 1.0;
      p2 = 0.0;

      // Loop up the recurrence relation to get
      // the Legendre polynomial evaluated at "z".
      for (j = 1; j <= nIpt; j++)
      {
        p3 = p2;
        p2 = p1;
        p1 = ((2.0*j-1.0) * z * p2 - (j-1.0)*p3) / j;
      }

      // "p1" is now the desired Legendre polynomial. We next compute "pp",
      // its derivative, by a standard relation involving also "p2", the polynomial
      // of one lower order.
      pp = nIpt * (z*p1 - p2) / (z*z - 1.0);
      z1 = z;
      z  = z1 - p1/pp;   // Newton's method
    }
    while (std::abs(p1/pp) > EPStmp);

    // Scale the root to the desired interval [0.0, 1.0] and put
    // in its symmetric counterpart.
    qrIpt[i-1]        = xm - xl*z;
    qrIpt[nIpt+1-i-1] = xm + xl*z;

    // Compute the weight and its symmetric counterpart.
    qwIpt[i-1]        = 2.0*xl/((1.0-z*z)*pp*pp);
    qwIpt[nIpt+1-i-1] = qwIpt[i-1];
  }

  //for (i=0; i<nIpt; ++i) {
  //  std::cout<<qrIpt[i]<<"\t"<<qwIpt[i]<<std::endl;
  //}
  //exit(0);
}
