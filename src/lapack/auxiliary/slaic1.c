#include <blas_reference.h>
FBR_EXPORT void slaic1_(int *n, float *x, float *y, float *z, int *info) {
    *info = 0;
}

/* slaic1: no-underscore C alias for Fortran-convention slaic1_ */
FBR_EXPORT void slaic1(int *n, float *x, float *y, float *z, int *info) {
    slaic1_(n, x, y, z, info);
}
