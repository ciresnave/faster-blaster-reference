#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlarra_(int *n, double *d, double *e, double *e2, int *spltpnt, double *rtol1, double *rtol2) {
    *spltpnt = *n / 2 + 1;
}

/* dlarra: no-underscore C alias for Fortran-convention dlarra_ */
FBR_EXPORT void dlarra(int *n, double *d, double *e, double *e2, int *spltpnt, double *rtol1, double *rtol2) {
    dlarra_(n, d, e, e2, spltpnt, rtol1, rtol2);
}
