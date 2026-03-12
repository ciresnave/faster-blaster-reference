/**
 * SLAED5 - Solve 2x2 secular equation for eigenvalue update
 *
 * Computes the I-th updated eigenvalue of a symmetric rank-one
 * modification: f(lambda) = rho + sum(z[i]^2/(d[i]-lambda))
 *
 * For the 2x2 case, uses stable closed-form solution.
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void slaed5_(int *i, float *d, float *z, float *delta, float *rho,
             float *dlam) {
  int ival = *i;

  if (ival < 1 || ival > 2) {
    *dlam = 0.0f;
    return;
  }

  float rho_val = *rho;
  float d1 = d[0];
  float d2 = d[1];
  float z1 = z[0];
  float z2 = z[1];

  float eps = FLT_EPSILON;

  /* Compute the updated eigenvalue */
  if (ival == 1) {
    /* Smaller eigenvalue */
    float temp = z1 * z1 + z2 * z2;
    float del = d2 - d1;

    if (fabsf(del) < eps * fmaxf(fabsf(d1), fabsf(d2))) {
      *dlam = d1 - rho_val * temp;
    } else {
      float w = rho_val * temp / del;
      if (w > 1.0f) {
        *dlam = d1 - w * del / (1.0f + sqrtf(1.0f + w));
      } else {
        *dlam = d1 - del * w / (1.0f + w);
      }
    }
  } else {
    /* Larger eigenvalue */
    float temp = z1 * z1 + z2 * z2;
    float del = d2 - d1;

    if (fabsf(del) < eps * fmaxf(fabsf(d1), fabsf(d2))) {
      *dlam = d2 + rho_val * temp;
    } else {
      float w = rho_val * temp / del;
      if (w > 1.0f) {
        *dlam = d2 + w * del / (1.0f + sqrtf(1.0f + w));
      } else {
        *dlam = d2 + del * w / (1.0f + w);
      }
    }
  }

  if (delta) {
    *delta = *dlam - (ival == 1 ? d1 : d2);
  }
}

/* slaed5: no-underscore C alias for Fortran-convention slaed5_ */
FBR_EXPORT void slaed5(int *i, float *d, float *z, float *delta, float *rho,
             float *dlam) {
    slaed5_(i, d, z, delta, rho, dlam);
}
