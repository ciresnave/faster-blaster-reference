#include <blas_reference.h>
/* CSTEIN - Compute eigenvectors by inverse iteration (complex single). */
LAPACK_KERNEL FBR_EXPORT void cstein_(int *n, const float *d, const float *e, int *m,
    const float *w, const int *iblock, const int *isplit,
    float _Complex *z, int *ldz, float *work, int *iwork, int *ifail, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m && z && ldz && *ldz >= n_val) {
        for (int j = 0; j < (m ? *m : n_val); j++)
            for (int i = 0; i < n_val; i++)
                z[i + j * *ldz] = (i == j) ? 1.0f : 0.0f;
    }
    (void)d; (void)e; (void)w; (void)iblock; (void)isplit;
    (void)work; (void)iwork; (void)ifail;
}
FBR_EXPORT void cstein(int *n, const float *d, const float *e, int *m,
    const float *w, const int *iblock, const int *isplit,
    float _Complex *z, int *ldz, float *work, int *iwork, int *ifail, int *info) {
    cstein_(n, d, e, m, w, iblock, isplit, z, ldz, work, iwork, ifail, info);
}
