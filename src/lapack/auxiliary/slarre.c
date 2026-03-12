#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slarre_(char *range, int *n, float *vl, float *vu, int *il, int *iu, float *d, float *e, float *e2,
                        float *rtol1, float *rtol2, float *spltol, int *nsplit, int *isplit, int *m, float *w,
                        float *werr, float *wgap, int *iblock, int *indexw, float *gers, float *pivmin, float *work,
                        int *iwork, int *info) {
    *m = 0;
}

/* slarre: no-underscore C alias for Fortran-convention slarre_ */
FBR_EXPORT void slarre(char *range, int *n, float *vl, float *vu, int *il, int *iu, float *d, float *e, float *e2,
                        float *rtol1, float *rtol2, float *spltol, int *nsplit, int *isplit, int *m, float *w,
                        float *werr, float *wgap, int *iblock, int *indexw, float *gers, float *pivmin, float *work,
                        int *iwork, int *info) {
    slarre_(range, n, vl, vu, il, iu, d, e, e2, rtol1, rtol2, spltol, nsplit, isplit, m, w, werr, wgap, iblock, indexw, gers, pivmin, work, iwork, info);
}
