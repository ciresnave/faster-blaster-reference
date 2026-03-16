#include <blas_reference.h>

/* sscal_ - Fortran-convention wrapper for cblas_sscal
 * Scales vector x by scalar alpha: x := alpha * x
 * Uses pass-by-reference convention (Fortran ABI)
 */
LAPACK_AUX FBR_EXPORT void sscal_(int *n, float *alpha, float *x, int *incx) {
    cblas_sscal(*n, *alpha, x, *incx);
}

FBR_EXPORT void sscal(int *n, float *alpha, float *x, int *incx) {
    sscal_(n, alpha, x, incx);
}


