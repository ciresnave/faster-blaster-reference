#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slarrb_(int *n, float *d, float *lld, int *ifirst, int *ilast, float *rtol1, float *rtol2, int *offset,
                        float *w, float *wgap, float *werr, float *work, int *iwork, float *pivmin, float *spdiam,
                        int *twist, int *info) {
    *info = 0;
}

/* slarrb: no-underscore C alias for Fortran-convention slarrb_ */
FBR_EXPORT void slarrb(int *n, float *d, float *lld, int *ifirst, int *ilast, float *rtol1, float *rtol2, int *offset,
                        float *w, float *wgap, float *werr, float *work, int *iwork, float *pivmin, float *spdiam,
                        int *twist, int *info) {
    slarrb_(n, d, lld, ifirst, ilast, rtol1, rtol2, offset, w, wgap, werr, work, iwork, pivmin, spdiam, twist, info);
}
