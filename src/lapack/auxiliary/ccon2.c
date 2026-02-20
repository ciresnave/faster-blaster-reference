/* ccon2 - Complex 2-norm condition estimate (stub) */
#include <blas_reference.h>
#include <stddef.h>
#include <math.h>

LAPACK_AUX void ccon2_(int *n, float *a, int *lda, float *anorm,
                       float *rcond, int *info) {
    (void)n; (void)a; (void)lda; (void)anorm; (void)rcond;
    if (info != NULL) *info = -999;
}
