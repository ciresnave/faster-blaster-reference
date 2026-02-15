/**
 * DLASV3 - Compute SVD of 3x3 upper bidiagonal matrix (double precision)
 * Same algorithm as SLASV3 but with double precision.
 */
#include <blas_reference.h>

#include <float.h>
#include "../../../include/blas_attributes.h"
#include <math.h>

LAPACK_KERNEL void dlasv3_(double *f, double *g, double *h, double *sv1, double *sv2,
             double *ssmin, double *ssmax, double *snr, double *thr,
             int *info) {
  *info = 0;
  double fval = *f, gval = *g, hval = *h;
  double fa = fabs(fval), ga = fabs(gval), ha = fabs(hval);
  double eps = DBL_EPSILON;

  if (fa == 0.0 && ga == 0.0 && ha == 0.0) {
    *ssmin = 0.0;
    *ssmax = 0.0;
    *sv1 = 0.0;
    *sv2 = 0.0;
    *snr = 1.0;
    *thr = 0.0;
    return;
  }

  double a11 = fval * fval;
  double a12 = fval * hval;
  double a22 = hval * hval + gval * gval;

  double trace = a11 + a22;
  double det = a11 * a22 - a12 * a12;
  double disc = trace * trace - 4.0 * det;

  if (disc < 0.0)
    disc = 0.0;

  double sqrtdisc = sqrt(disc);
  double lambda_max = 0.5 * (trace + sqrtdisc);
  double lambda_min = 0.5 * (trace - sqrtdisc);

  if (lambda_max < 0.0)
    lambda_max = 0.0;
  if (lambda_min < 0.0)
    lambda_min = 0.0;

  *ssmax = sqrt(lambda_max);
  *ssmin = sqrt(lambda_min);
  *sv1 = *ssmax;
  *sv2 = *ssmin;

  if (fabs(a12) > eps * fmax(a11, a22)) {
    double tau = (a11 - lambda_max) / a12;
    double c = 1.0 / sqrt(1.0 + tau * tau);
    double s = tau * c;
    *snr = sqrt(c * c + s * s);
    *thr = atan2(s, c);
  } else {
    *snr = 1.0;
    *thr = 0.0;
  }

  if (*ssmax < eps * fmax(fa, fmax(ga, ha))) {
    *ssmax = 0.0;
    *ssmin = 0.0;
  }
}

