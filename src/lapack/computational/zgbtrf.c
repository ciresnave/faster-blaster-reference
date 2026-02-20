/* zgbtrf - Banded LU factorization complex double (stub) */
#include <blas_reference.h>
#include <stddef.h>
#include "../../../include/complex_math_builtins.h"
#include <math.h>

LAPACK_KERNEL void zgbtrf_(int *m, int *n, int *kl, int *ku, double _Complex *ab,
                           int *ldab, int *ipiv, int *info) {
    (void)m; (void)n; (void)kl; (void)ku; (void)ab; (void)ldab; (void)ipiv;
    if (info != NULL) *info = -999;
}
