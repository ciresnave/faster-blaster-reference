#include <blas_reference.h>
FBR_EXPORT void dlagv2_(int *n, double *x, double *y, double *z, int *info) {
    *info = 0;
}

/* dlagv2: no-underscore C alias for Fortran-convention dlagv2_ */
FBR_EXPORT void dlagv2(int *n, double *x, double *y, double *z, int *info) {
    dlagv2_(n, x, y, z, info);
}
