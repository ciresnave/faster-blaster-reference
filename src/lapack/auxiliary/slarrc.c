#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slarrc_(char *jobt, int *n, float *vl, float *vu, float *d, float *e, float *pivmin, int *isplit,
                        int *m, int *tlmax, float *lam, int *iwork, int *info) {
    *m = 0;
}

/* slarrc: no-underscore C alias for Fortran-convention slarrc_ */
FBR_EXPORT void slarrc(char *jobt, int *n, float *vl, float *vu, float *d, float *e, float *pivmin, int *isplit,
                        int *m, int *tlmax, float *lam, int *iwork, int *info) {
    slarrc_(jobt, n, vl, vu, d, e, pivmin, isplit, m, tlmax, lam, iwork, info);
}
