/**
 * @file dlartj.c
 * @brief DLARTJ - Jacobi rotation (double)
 */

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlartj_(double *c, double *s, double *c_inv, double *s_inv) {
  double cc = *c;
  double ss = *s;

  *c_inv = cc;
  *s_inv = -ss;
}



