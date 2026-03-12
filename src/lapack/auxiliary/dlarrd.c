#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlarrd_(char *range, char *order, int *n, double *vl, double *vu, int *il, int *iu, double *gers,
                        double *reltol, double *d, double *e, double *e2, double *pivmin, int *nsplit, int *isplit,
                        int *m, double *w, double *werr, double *wl, double *wu, int *iblock, int *indexw, double *work,
                        int *iwork, int *info) {
    *m = 0;
}

/* dlarrd: no-underscore C alias for Fortran-convention dlarrd_ */
FBR_EXPORT void dlarrd(char *range, char *order, int *n, double *vl, double *vu, int *il, int *iu, double *gers,
                        double *reltol, double *d, double *e, double *e2, double *pivmin, int *nsplit, int *isplit,
                        int *m, double *w, double *werr, double *wl, double *wu, int *iblock, int *indexw, double *work,
                        int *iwork, int *info) {
    dlarrd_(range, order, n, vl, vu, il, iu, gers, reltol, d, e, e2, pivmin, nsplit, isplit, m, w, werr, wl, wu, iblock, indexw, work, iwork, info);
}
