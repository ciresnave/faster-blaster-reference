#include <blas_reference.h>

/* dscal_ - Fortran-convention wrapper for cblas_dscal
 * Scales vector x by scalar alpha: x := alpha * x
 * Uses pass-by-reference convention (Fortran ABI)
 */
LAPACK_AUX FBR_EXPORT void dscal_(int *n, double *alpha, double *x, int *incx) {
    cblas_dscal(*n, *alpha, x, *incx);
}

FBR_EXPORT void dscal(int *n, double *alpha, double *x, int *incx) {
    dscal_(n, alpha, x, incx);
}


