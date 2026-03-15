#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slar1v_(int *n, int *b1, int *bn, float *lamb, float *d, float *l, float *ld, float *lld, float *pivmin,
                        float *gaptol, float *z, int *wantnc, int *negcnt, float *ztz, float *mingma, int *r,
                        int *isuppz, float *work) {
    *negcnt = 0;
}

/* slar1v: no-underscore C alias for Fortran-convention slar1v_ */
FBR_EXPORT void slar1v(int *n, int *b1, int *bn, float *lamb, float *d, float *l, float *ld, float *lld, float *pivmin,
                        float *gaptol, float *z, int *wantnc, int *negcnt, float *ztz, float *mingma, int *r,
                        int *isuppz, float *work) {
    slar1v_(n, b1, bn, lamb, d, l, ld, lld, pivmin, gaptol, z, wantnc, negcnt, ztz, mingma, r, isuppz, work);
}
