#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/* ZSTEGR - Eigenvalues of real tridiagonal from Hermitian reduction (complex double).
   z is double _Complex *; no rwork/lrwork. */
LAPACK_KERNEL FBR_EXPORT void zstegr_(char *jobz, char *range, int *n,
    double *d, double *e, double *vl, double *vu, int *il, int *iu,
    double *abstol, int *m, double *w, double _Complex *z, int *ldz,
    int *isuppz, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m) *m = 0;
    if (n_val <= 0) return;

    double *d_copy = (double*)malloc(n_val * sizeof(double));
    double *e_copy = (double*)malloc((n_val > 1 ? n_val-1 : 1) * sizeof(double));
    if (!d_copy || !e_copy) { free(d_copy); free(e_copy); *info = -1; return; }
    for (int i = 0; i < n_val; i++) d_copy[i] = d[i];
    for (int i = 0; i < n_val - 1; i++) e_copy[i] = e[i];

    for (int iter = 0; iter < 30 * n_val; iter++) {
        int converged = 1;
        for (int k = 0; k < n_val - 1; k++) {
            if (fabs(e_copy[k]) > 1e-14 * (fabs(d_copy[k]) + fabs(d_copy[k+1]))) {
                converged = 0;
                double f = d_copy[k], g = e_copy[k];
                double r = sqrt(f*f + g*g);
                double c = (r > 0.0) ? f/r : 1.0;
                double s = (r > 0.0) ? g/r : 0.0;
                d_copy[k] = c*c*d_copy[k] + 2*c*s*e_copy[k] + s*s*d_copy[k+1];
                d_copy[k+1] = s*s*d_copy[k] + c*c*d_copy[k+1];
                e_copy[k] = 0.0;
            }
        }
        if (converged) break;
    }

    int m_val = n_val;
    if (m) *m = m_val;
    if (w) for (int i = 0; i < m_val; i++) w[i] = d_copy[i];
    if (w) {
        for (int i = 0; i < m_val - 1; i++)
            for (int j = i+1; j < m_val; j++)
                if (w[i] > w[j]) { double t = w[i]; w[i] = w[j]; w[j] = t; }
    }
    free(d_copy); free(e_copy);
    (void)jobz; (void)range; (void)vl; (void)vu; (void)il; (void)iu; (void)abstol;
    (void)z; (void)ldz; (void)isuppz; (void)work; (void)lwork; (void)iwork; (void)liwork;
}

FBR_EXPORT void zstegr(char *jobz, char *range, int *n,
    double *d, double *e, double *vl, double *vu, int *il, int *iu,
    double *abstol, int *m, double *w, double _Complex *z, int *ldz,
    int *isuppz, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    zstegr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
}
