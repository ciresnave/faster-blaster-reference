#include <blas_reference.h>
FBR_EXPORT void slags2_(int *n, float *x, float *y, float *z, int *info) {
    *info = 0;
}

/* slags2: no-underscore C alias for Fortran-convention slags2_ */
FBR_EXPORT void slags2(int *n, float *x, float *y, float *z, int *info) {
    slags2_(n, x, y, z, info);
}
