#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaqr0_(int *wantt, int *wantz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr, float *wi,
                        int *iloz, int *ihiz, float *z, int *ldz, float *work, int *lwork, int *info) {
    *info = 0;
    int nn = *n;
}

/* slaqr0: no-underscore C alias for Fortran-convention slaqr0_ */
FBR_EXPORT void slaqr0(int *wantt, int *wantz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr, float *wi,
                        int *iloz, int *ihiz, float *z, int *ldz, float *work, int *lwork, int *info) {
    slaqr0_(wantt, wantz, n, ilo, ihi, h, ldh, wr, wi, iloz, ihiz, z, ldz, work, lwork, info);
}
