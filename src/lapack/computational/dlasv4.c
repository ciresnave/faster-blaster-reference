/**
 * DLASV4 - Compute SVD of 2x2 triangular matrix (double precision)
 * Same algorithm as SLASV4 but with double precision.
 */
#include <blas_reference.h>

#include <float.h>
#include "../../../include/blas_attributes.h"
#include <math.h>

LAPACK_KERNEL void dlasv4_(double *d1, double *d2, double *d3, double *d4, double *rtol1,
             double *rtol2, double *sigma, double *theta, double *cs,
             double *sn, int *info) {
  *info = 0;

  if (!d1 || !d2 || !d3 || !sigma) {
    *info = -1;
    return;
  }

  double d1val = *d1, d2val = *d2, d3val = *d3;
  double eps = DBL_EPSILON;
  double safmin = DBL_MIN / eps;
  double safmax = 1.0 / safmin;

  double ad1 = fabs(d1val), ad2 = fabs(d2val), ad3 = fabs(d3val);

  if (ad1 == 0.0 && ad3 == 0.0) {
    *sigma = ad2;
    *cs = 1.0;
    *sn = 0.0;
    *theta = 0.0;
    return;
  }

  if (ad2 == 0.0 && ad3 == 0.0) {
    *sigma = ad1;
    *cs = 1.0;
    *sn = 0.0;
    *theta = 0.0;
    return;
  }

  double a11 = d1val * d1val + d3val * d3val;
  double a12 = d1val * d2val;
  double a22 = d2val * d2val;

  double trace = a11 + a22;
  double det = a11 * a22 - a12 * a12;
  double disc = trace * trace - 4.0 * det;

  if (disc < 0.0)
    disc = 0.0;

  double sqrtdisc = sqrt(disc);
  double lambda1 = 0.5 * (trace + sqrtdisc);
  double lambda2 = 0.5 * (trace - sqrtdisc);

  *sigma = sqrt(fmax(lambda1, 0.0));
  double sigma2 = sqrt(fmax(lambda2, 0.0));

  if (fabs(a12) > eps * fmax(a11, a22)) {
    double tau = (a11 - lambda1) / a12;
    if (fabs(tau) < safmax) {
      *cs = 1.0 / sqrt(1.0 + tau * tau);
      *sn = tau * (*cs);
    } else {
      *cs = 0.0;
      *sn = 1.0;
    }
  } else {
    *cs = 1.0;
    *sn = 0.0;
  }

  if (ad3 > eps * ad1) {
    *theta = atan2(d3val, d1val);
  } else {
    *theta = 0.0;
  }

  if (rtol1)
    *rtol1 = eps * (*sigma);
  if (rtol2)
    *rtol2 = eps * sigma2;
}

