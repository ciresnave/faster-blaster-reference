/**
 * SLASV3 - Compute SVD of 3x3 upper bidiagonal matrix
 *
 * Computes singular values and rotation parameters for:
 *   [ F  H  0 ]
 *   [ 0  G  0 ]
 *   [ 0  0  0 ]
 *
 * Returns two largest singular values and rotation parameters.
 *
 * Algorithm: Compute via characteristic polynomial with stable formulas.
 */
#include <blas_reference.h>

#include <float.h>
#include <math.h>

LAPACK_KERNEL void slasv3_(float *f, float *g, float *h, float *sv1, float *sv2, float *ssmin,
             float *ssmax, float *snr, float *thr, int *info) {
  *info = 0;

  float fval = *f;
  float gval = *g;
  float hval = *h;

  float fa = fabsf(fval);
  float ga = fabsf(gval);
  float ha = fabsf(hval);

  float eps = FLT_EPSILON;

  /* Quick return for zero matrix */
  if (fa == 0.0f && ga == 0.0f && ha == 0.0f) {
    *ssmin = 0.0f;
    *ssmax = 0.0f;
    *sv1 = 0.0f;
    *sv2 = 0.0f;
    *snr = 1.0f;
    *thr = 0.0f;
    return;
  }

  /* Form A'A where A is the 2x2 upper bidiagonal [F H; 0 G] */
  /* A'A = [F^2, F*H; F*H, H^2+G^2] */
  float a11 = fval * fval;
  float a12 = fval * hval;
  float a22 = hval * hval + gval * gval;

  /* Compute eigenvalues of A'A */
  float trace = a11 + a22;
  float det = a11 * a22 - a12 * a12;
  float disc = trace * trace - 4.0f * det;

  if (disc < 0.0f)
    disc = 0.0f; /* Numerical safety */

  float sqrtdisc = sqrtf(disc);
  float lambda_max = 0.5f * (trace + sqrtdisc);
  float lambda_min = 0.5f * (trace - sqrtdisc);

  /* Ensure non-negative */
  if (lambda_max < 0.0f)
    lambda_max = 0.0f;
  if (lambda_min < 0.0f)
    lambda_min = 0.0f;

  /* Singular values */
  *ssmax = sqrtf(lambda_max);
  *ssmin = sqrtf(lambda_min);
  *sv1 = *ssmax;
  *sv2 = *ssmin;

  /* Compute rotation parameters */
  if (fabsf(a12) > eps * fmaxf(a11, a22)) {
    /* Non-trivial rotation needed */
    float tau = (a11 - lambda_max) / a12;
    float c = 1.0f / sqrtf(1.0f + tau * tau);
    float s = tau * c;
    *snr = sqrtf(c * c + s * s);
    *thr = atan2f(s, c);
  } else {
    /* Nearly diagonal */
    *snr = 1.0f;
    *thr = 0.0f;
  }

  /* Additional stability check */
  if (*ssmax < eps * fmaxf(fa, fmaxf(ga, ha))) {
    *ssmax = 0.0f;
    *ssmin = 0.0f;
  }
}

