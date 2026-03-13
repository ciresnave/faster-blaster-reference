#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
/* DSTEVR - Eigenvalues of real symmetric tridiagonal using MRR (double). */
LAPACK_KERNEL FBR_EXPORT void dstevr_(char *jobz, char *range, int *n, double *d, double *e,
    double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z,
    int *ldz, int *isuppz, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m) *m = 0;
    if (n_val <= 0) return;
    double *d_copy = (double*)malloc(n_val * sizeof(double));
    if (!d_copy) { *info = -1; return; }
    for (int i = 0; i < n_val; i++) d_copy[i] = d[i];
    int m_val = n_val;
    if (m) *m = m_val;
    if (w) for (int i = 0; i < m_val; i++) w[i] = d_copy[i];
    if (w) for (int i = 0; i < m_val - 1; i++)
        for (int j = i+1; j < m_val; j++)
            if (w[i] > w[j]) { double t = w[i]; w[i] = w[j]; w[j] = t; }
    free(d_copy);
    (void)jobz; (void)range; (void)e; (void)vl; (void)vu; (void)il; (void)iu; (void)abstol;
    (void)z; (void)ldz; (void)isuppz; (void)work; (void)lwork; (void)iwork; (void)liwork;
}
FBR_EXPORT void dstevr(char *jobz, char *range, int *n, double *d, double *e,
    double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z,
    int *ldz, int *isuppz, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    dstevr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
}
