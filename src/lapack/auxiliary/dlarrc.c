#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlarrc_(char *jobt, int *n, double *vl, double *vu, double *d, double *e, double *pivmin, int *isplit,
                        int *m, int *tlmax, double *lam, int *iwork, int *info) {
    *m = 0;
}

/* dlarrc: no-underscore C alias for Fortran-convention dlarrc_ */
FBR_EXPORT void dlarrc(char *jobt, int *n, double *vl, double *vu, double *d, double *e, double *pivmin, int *isplit,
                        int *m, int *tlmax, double *lam, int *iwork, int *info) {
    dlarrc_(jobt, n, vl, vu, d, e, pivmin, isplit, m, tlmax, lam, iwork, info);
}
