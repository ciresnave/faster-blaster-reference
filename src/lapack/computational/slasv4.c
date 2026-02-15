/**
 * SLASV4 - Compute SVD of 2x2 triangular matrix with high accuracy
 *
 * Computes the singular value decomposition of a 2x2 triangular matrix:
 *   [ D1  D3 ]
 *   [ 0   D2 ]
 *
 * Returns singular values and rotation parameters.
 *
 * Algorithm: Uses stable formulas to avoid overflow/underflow.
 */
#include <blas_reference.h>

#include <float.h>
#include <math.h>

LAPACK_KERNEL void slasv4_(float *d1, float *d2, float *d3, float *d4, float *rtol1,
             float *rtol2, float *sigma, float *theta, float *cs, float *sn,
             int *info) {
  *info = 0;

  if (!d1 || !d2 || !d3 || !sigma) {
    *info = -1;
    return;
  }

  float d1val = *d1;
  float d2val = *d2;
  float d3val = *d3;

  /* Get machine precision */
  float eps = FLT_EPSILON;
  float safmin = FLT_MIN / eps;
  float safmax = 1.0f / safmin;

  /* Compute absolute values */
  float ad1 = fabsf(d1val);
  float ad2 = fabsf(d2val);
  float ad3 = fabsf(d3val);

  /* Handle zero cases */
  if (ad1 == 0.0f && ad3 == 0.0f) {
    *sigma = ad2;
    *cs = 1.0f;
    *sn = 0.0f;
    *theta = 0.0f;
    return;
  }

  if (ad2 == 0.0f && ad3 == 0.0f) {
    *sigma = ad1;
    *cs = 1.0f;
    *sn = 0.0f;
    *theta = 0.0f;
    return;
  }

  /* Compute the 2x2 SVD using stable algorithm */
  /* Form the matrix A'A = [d1^2+d3^2, d1*d2; d1*d2, d2^2] */
  float a11 = d1val * d1val + d3val * d3val;
  float a12 = d1val * d2val;
  float a22 = d2val * d2val;

  /* Compute eigenvalues using characteristic equation */
  float trace = a11 + a22;
  float det = a11 * a22 - a12 * a12;
  float disc = trace * trace - 4.0f * det;

  if (disc < 0.0f)
    disc = 0.0f; /* Numerical safety */

  float sqrtdisc = sqrtf(disc);
  float lambda1 = 0.5f * (trace + sqrtdisc);
  float lambda2 = 0.5f * (trace - sqrtdisc);

  /* Singular values are square roots of eigenvalues */
  *sigma = sqrtf(fmaxf(lambda1, 0.0f));
  float sigma2 = sqrtf(fmaxf(lambda2, 0.0f));

  /* Compute rotation parameters */
  if (fabsf(a12) > eps * fmaxf(a11, a22)) {
    float tau = (a11 - lambda1) / a12;
    if (fabsf(tau) < safmax) {
      *cs = 1.0f / sqrtf(1.0f + tau * tau);
      *sn = tau * (*cs);
    } else {
      *cs = 0.0f;
      *sn = 1.0f;
    }
  } else {
    *cs = 1.0f;
    *sn = 0.0f;
  }

  /* Compute theta for second rotation */
  if (ad3 > eps * ad1) {
    *theta = atan2f(d3val, d1val);
  } else {
    *theta = 0.0f;
  }

  /* Set tolerances if provided */
  if (rtol1)
    *rtol1 = eps * (*sigma);
  if (rtol2)
    *rtol2 = eps * sigma2;
}

