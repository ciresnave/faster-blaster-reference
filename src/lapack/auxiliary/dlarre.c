#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlarre_(char *range, int *n, double *vl, double *vu, int *il, int *iu, double *d, double *e, double *e2,
                        double *rtol1, double *rtol2, double *spltol, int *nsplit, int *isplit, int *m, double *w,
                        double *werr, double *wgap, int *iblock, int *indexw, double *gers, double *pivmin,
                        double *work, int *iwork, int *info) {
    *m = 0;
}

/* dlarre: no-underscore C alias for Fortran-convention dlarre_ */
FBR_EXPORT void dlarre(char *range, int *n, double *vl, double *vu, int *il, int *iu, double *d, double *e, double *e2,
                        double *rtol1, double *rtol2, double *spltol, int *nsplit, int *isplit, int *m, double *w,
                        double *werr, double *wgap, int *iblock, int *indexw, double *gers, double *pivmin,
                        double *work, int *iwork, int *info) {
    dlarre_(range, n, vl, vu, il, iu, d, e, e2, rtol1, rtol2, spltol, nsplit, isplit, m, w, werr, wgap, iblock, indexw, gers, pivmin, work, iwork, info);
}
