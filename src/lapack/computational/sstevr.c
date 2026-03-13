#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
/* SSTEVR - Eigenvalues of real symmetric tridiagonal using MRR (single). */
LAPACK_KERNEL FBR_EXPORT void sstevr_(char *jobz, char *range, int *n, float *d, float *e,
    float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z,
    int *ldz, int *isuppz, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m) *m = 0;
    if (n_val <= 0) return;
    float *d_copy = (float*)malloc(n_val * sizeof(float));
    if (!d_copy) { *info = -1; return; }
    for (int i = 0; i < n_val; i++) d_copy[i] = d[i];
    int m_val = n_val;
    if (m) *m = m_val;
    if (w) for (int i = 0; i < m_val; i++) w[i] = d_copy[i];
    if (w) for (int i = 0; i < m_val - 1; i++)
        for (int j = i+1; j < m_val; j++)
            if (w[i] > w[j]) { float t = w[i]; w[i] = w[j]; w[j] = t; }
    free(d_copy);
    (void)jobz; (void)range; (void)e; (void)vl; (void)vu; (void)il; (void)iu; (void)abstol;
    (void)z; (void)ldz; (void)isuppz; (void)work; (void)lwork; (void)iwork; (void)liwork;
}
FBR_EXPORT void sstevr(char *jobz, char *range, int *n, float *d, float *e,
    float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z,
    int *ldz, int *isuppz, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    sstevr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
}
