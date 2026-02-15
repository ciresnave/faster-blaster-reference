/**
 * @file sprec.c
 * @brief SPREC - Compute precision/scale factor
 * Computes appropriate precision for iterative refinement
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void sprec_(float *anorm, float *bnorm, float *xnorm,
                          float *prec) {
  float eps = 1.1920929e-07f; // Machine epsilon for float

  if (*anorm == 0.0f || *xnorm == 0.0f) {
    *prec = eps;
  } else {
    // Precision estimate: eps * (||A|| * ||x|| + ||b||) / ||b||
    float num = eps * (*anorm * *xnorm + *bnorm);
    *prec = (*bnorm > 0.0f) ? (num / *bnorm) : eps;
  }
}


