#include "blas_attributes.h"
#include "blas_complex.h"
#include <blas_reference.h>

/* zrcond - Estimate reciprocal condition number for double complex matrix (stub) */
LAPACK_AUX FBR_EXPORT void zrcond_(int *n, double *a, int *lda, double *anorm, double *rcond, int *info) {
    (void)n;
    (void)a;
    (void)lda;
    (void)anorm;
    if (rcond)
        *rcond = 1.0;
    if (info)
        *info = 0;
}
