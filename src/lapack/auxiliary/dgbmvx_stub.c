/* dgbmvx_ stub - TODO: implement */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dgbmvx_(int *n, int *info) {
    /* TODO: implement full dgbmvx_ */
    (void)n;
    *info = 0;
}

/* dgbmvx: no-underscore C alias for Fortran-convention dgbmvx_ */
FBR_EXPORT void dgbmvx(int *n, int *info) {
    dgbmvx_(n, info);
}
