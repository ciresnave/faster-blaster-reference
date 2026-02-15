/**
 * @file dprec.c
 * @brief DPREC - Precision computation (double)
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dprec_(double *anorm, double *bnorm, double *xnorm,
                          double *prec) {
  double eps = 2.220446049250313e-16; // Machine epsilon for double

  if (*anorm == 0.0 || *xnorm == 0.0) {
    *prec = eps;
  } else {
    double num = eps * (*anorm * *xnorm + *bnorm);
    *prec = (*bnorm > 0.0) ? (num / *bnorm) : eps;
  }
}


