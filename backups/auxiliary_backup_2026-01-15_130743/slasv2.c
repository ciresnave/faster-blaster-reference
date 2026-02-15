/**
 * @file slasv2.c
 * @brief SLASV2 - Compute SVD of 2x2 triangular matrix
 * Given F, G, H, computes singular values and vectors
 */

#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void slasv2_(const float *f, const float *g, const float *h,
                           float *ssmin, float *ssmax, float *snr, float *csr,
                           float *snl, float *csl) {
  float ft = *f;
  float fa = fabsf(ft);
  float gt = *g;
  float ga = fabsf(gt);
  float ht = *h;
  float ha = fabsf(ht);

  float fhmn = (fa < ha) ? fa : ha;
  float fhmx = (fa > ha) ? fa : ha;

  if (fhmn == 0.0f) {
    *ssmin = 0.0f;
    if (fhmx == 0.0f) {
      *ssmax = ga;
      *csl = 1.0f;
      *snl = 0.0f;
      *csr = 1.0f;
      *snr = 0.0f;
    } else {
      *ssmax = (ga > fhmx) ? ga : fhmx;
      *csl = 1.0f;
      *snl = 0.0f;
      *csr = 0.0f;
      *snr = 1.0f;
    }
  } else {
    float as = fhmn + fhmx;
    float at = (fhmx - fhmn) / as;
    float au = (ga / as) * (ga / as);
    float c = 2.0f * (fhmn * fhmx);
    float d = sqrtf(at * at + au) + at;
    *ssmax = as * d;
    *ssmin = (c / d) / as;
    *csl = *csr = 1.0f;
    *snl = *snr = 0.0f;
  }
}


