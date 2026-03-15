/* sgbmvx_ stub - TODO: implement */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void sgbmvx_(int *n, int *info) {
    /* TODO: implement full sgbmvx_ */
    (void)n;
    *info = 0;
}

/* sgbmvx: no-underscore C alias for Fortran-convention sgbmvx_ */
FBR_EXPORT void sgbmvx(int *n, int *info) {
    sgbmvx_(n, info);
}
