#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlar1v_(int *n, int *b1, int *bn, double *lamb, double *d, double *l, double *ld, double *lld,
                        double *pivmin, double *gaptol, double *z, int *wantnc, int *negcnt, double *ztz,
                        double *mingma, int *r, int *isuppz, double *work) {
    *negcnt = 0;
}

/* dlar1v: no-underscore C alias for Fortran-convention dlar1v_ */
FBR_EXPORT void dlar1v(int *n, int *b1, int *bn, double *lamb, double *d, double *l, double *ld, double *lld,
                        double *pivmin, double *gaptol, double *z, int *wantnc, int *negcnt, double *ztz,
                        double *mingma, int *r, int *isuppz, double *work) {
    dlar1v_(n, b1, bn, lamb, d, l, ld, lld, pivmin, gaptol, z, wantnc, negcnt, ztz, mingma, r, isuppz, work);
}
