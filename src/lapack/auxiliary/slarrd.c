#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slarrd_(char *range, char *order, int *n, float *vl, float *vu, int *il, int *iu, float *gers,
                        float *reltol, float *d, float *e, float *e2, float *pivmin, int *nsplit, int *isplit, int *m,
                        float *w, float *werr, float *wl, float *wu, int *iblock, int *indexw, float *work, int *iwork,
                        int *info) {
    *m = 0;
}

/* slarrd: no-underscore C alias for Fortran-convention slarrd_ */
FBR_EXPORT void slarrd(char *range, char *order, int *n, float *vl, float *vu, int *il, int *iu, float *gers,
                        float *reltol, float *d, float *e, float *e2, float *pivmin, int *nsplit, int *isplit, int *m,
                        float *w, float *werr, float *wl, float *wu, int *iblock, int *indexw, float *work, int *iwork,
                        int *info) {
    slarrd_(range, order, n, vl, vu, il, iu, gers, reltol, d, e, e2, pivmin, nsplit, isplit, m, w, werr, wl, wu, iblock, indexw, work, iwork, info);
}
