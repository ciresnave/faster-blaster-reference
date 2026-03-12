#include <blas_reference.h>
FBR_EXPORT void dlaic1_(int *n, double *x, double *y, double *z, int *info) {
    *info = 0;
}

/* dlaic1: no-underscore C alias for Fortran-convention dlaic1_ */
FBR_EXPORT void dlaic1(int *n, double *x, double *y, double *z, int *info) {
    dlaic1_(n, x, y, z, info);
}
