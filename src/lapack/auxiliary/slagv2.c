#include <blas_reference.h>
FBR_EXPORT void slagv2_(int *n, float *x, float *y, float *z, int *info) {
    *info = 0;
}

/* slagv2: no-underscore C alias for Fortran-convention slagv2_ */
FBR_EXPORT void slagv2(int *n, float *x, float *y, float *z, int *info) {
    slagv2_(n, x, y, z, info);
}
