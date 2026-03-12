#include <blas_reference.h>
FBR_EXPORT void dlags2_(int *n, double *x, double *y, double *z, int *info) {
    *info = 0;
}

/* dlags2: no-underscore C alias for Fortran-convention dlags2_ */
FBR_EXPORT void dlags2(int *n, double *x, double *y, double *z, int *info) {
    dlags2_(n, x, y, z, info);
}
