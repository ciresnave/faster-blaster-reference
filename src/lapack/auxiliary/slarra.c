#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slarra_(int *n, float *d, float *e, float *e2, int *spltpnt, float *rtol1, float *rtol2) {
    *spltpnt = *n / 2 + 1;
}

/* slarra: no-underscore C alias for Fortran-convention slarra_ */
FBR_EXPORT void slarra(int *n, float *d, float *e, float *e2, int *spltpnt, float *rtol1, float *rtol2) {
    slarra_(n, d, e, e2, spltpnt, rtol1, rtol2);
}
