/**
 * @file dlasv2.c
 * @brief DLASV2 - Compute SVD of 2x2 triangular matrix (double)
 */

#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void dlasv2_(const double *f, const double *g, const double *h,
                           double *ssmin, double *ssmax, double *snr,
                           double *csr, double *snl, double *csl) {
  double ft = *f;
  double fa = fabs(ft);
  double gt = *g;
  double ga = fabs(gt);
  double ht = *h;
  double ha = fabs(ht);

  double fhmn = (fa < ha) ? fa : ha;
  double fhmx = (fa > ha) ? fa : ha;

  if (fhmn == 0.0) {
    *ssmin = 0.0;
    if (fhmx == 0.0) {
      *ssmax = ga;
      *csl = 1.0;
      *snl = 0.0;
      *csr = 1.0;
      *snr = 0.0;
    } else {
      *ssmax = (ga > fhmx) ? ga : fhmx;
      *csl = 1.0;
      *snl = 0.0;
      *csr = 0.0;
      *snr = 1.0;
    }
  } else {
    double as = fhmn + fhmx;
    double at = (fhmx - fhmn) / as;
    double au = (ga / as) * (ga / as);
    double c = 2.0 * (fhmn * fhmx);
    double d = sqrt(at * at + au) + at;
    *ssmax = as * d;
    *ssmin = (c / d) / as;
    *csl = *csr = 1.0;
    *snl = *snr = 0.0;
  }
}


