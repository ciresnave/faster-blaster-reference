#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlarrb_(int *n, double *d, double *lld, int *ifirst, int *ilast, double *rtol1, double *rtol2,
                        int *offset, double *w, double *wgap, double *werr, double *work, int *iwork, double *pivmin,
                        double *spdiam, int *twist, int *info) {
    *info = 0;
}

/* dlarrb: no-underscore C alias for Fortran-convention dlarrb_ */
FBR_EXPORT void dlarrb(int *n, double *d, double *lld, int *ifirst, int *ilast, double *rtol1, double *rtol2,
                        int *offset, double *w, double *wgap, double *werr, double *work, int *iwork, double *pivmin,
                        double *spdiam, int *twist, int *info) {
    dlarrb_(n, d, lld, ifirst, ilast, rtol1, rtol2, offset, w, wgap, werr, work, iwork, pivmin, spdiam, twist, info);
}
