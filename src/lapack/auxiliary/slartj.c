/**
 * @file slartj.c
 * @brief SLARTJ - Compute Jacobi rotation parameters
 * Given c, s, computes inverse rotation
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void slartj_(float *c, float *s, float *c_inv, float *s_inv) {
  float cc = *c;
  float ss = *s;

  // Inverse rotation: [c -s; s c]^-1 = [c s; -s c]
  *c_inv = cc;
  *s_inv = -ss;
}


