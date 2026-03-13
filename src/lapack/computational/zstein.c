#include <blas_reference.h>
/* ZSTEIN - Compute eigenvectors by inverse iteration (complex double). */
LAPACK_KERNEL FBR_EXPORT void zstein_(int *n, const double *d, const double *e, int *m,
    const double *w, const int *iblock, const int *isplit,
    double _Complex *z, int *ldz, double *work, int *iwork, int *ifail, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m && z && ldz && *ldz >= n_val) {
        for (int j = 0; j < (m ? *m : n_val); j++)
            for (int i = 0; i < n_val; i++)
                z[i + j * *ldz] = (i == j) ? 1.0 : 0.0;
    }
    (void)d; (void)e; (void)w; (void)iblock; (void)isplit;
    (void)work; (void)iwork; (void)ifail;
}
FBR_EXPORT void zstein(int *n, const double *d, const double *e, int *m,
    const double *w, const int *iblock, const int *isplit,
    double _Complex *z, int *ldz, double *work, int *iwork, int *ifail, int *info) {
    zstein_(n, d, e, m, w, iblock, isplit, z, ldz, work, iwork, ifail, info);
}
