#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaqr0_(int *wantt, int *wantz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr, double *wi,
                        int *iloz, int *ihiz, double *z, int *ldz, double *work, int *lwork, int *info) {
    *info = 0;
    int nn = *n;
}

/* dlaqr0: no-underscore C alias for Fortran-convention dlaqr0_ */
FBR_EXPORT void dlaqr0(int *wantt, int *wantz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr, double *wi,
                        int *iloz, int *ihiz, double *z, int *ldz, double *work, int *lwork, int *info) {
    dlaqr0_(wantt, wantz, n, ilo, ihi, h, ldh, wr, wi, iloz, ihiz, z, ldz, work, lwork, info);
}
