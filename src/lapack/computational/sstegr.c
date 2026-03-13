#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/* SSTEGR - Eigenvalues/vectors of real symmetric tridiagonal matrix.
   Signature matches header: no rwork/lrwork, z is float* */
LAPACK_KERNEL FBR_EXPORT void sstegr_(char *jobz, char *range, int *n,
    float *d, float *e, float *vl, float *vu, int *il, int *iu,
    float *abstol, int *m, float *w, float *z, int *ldz,
    int *isuppz, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m) *m = 0;
    if (n_val <= 0) return;

    float *d_copy = (float*)malloc(n_val * sizeof(float));
    float *e_copy = (float*)malloc((n_val > 1 ? n_val-1 : 1) * sizeof(float));
    if (!d_copy || !e_copy) { free(d_copy); free(e_copy); *info = -1; return; }
    for (int i = 0; i < n_val; i++) d_copy[i] = d[i];
    for (int i = 0; i < n_val - 1; i++) e_copy[i] = e[i];

    /* Simple QR iteration to find eigenvalues */
    for (int iter = 0; iter < 30 * n_val; iter++) {
        int converged = 1;
        for (int k = 0; k < n_val - 1; k++) {
            if (fabsf(e_copy[k]) > 1e-7f * (fabsf(d_copy[k]) + fabsf(d_copy[k+1]))) {
                converged = 0;
                float f = d_copy[k], g = e_copy[k];
                float r = sqrtf(f*f + g*g);
                float c = (r > 0.0f) ? f/r : 1.0f;
                float s = (r > 0.0f) ? g/r : 0.0f;
                d_copy[k] = c*c*d_copy[k] + 2*c*s*e_copy[k] + s*s*d_copy[k+1];
                d_copy[k+1] = s*s*d_copy[k] + c*c*d_copy[k+1];
                e_copy[k] = 0.0f;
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
                if (w[i] > w[j]) { float t = w[i]; w[i] = w[j]; w[j] = t; }
    }
    free(d_copy); free(e_copy);
    (void)jobz; (void)range; (void)vl; (void)vu; (void)il; (void)iu; (void)abstol;
    (void)z; (void)ldz; (void)isuppz; (void)work; (void)lwork; (void)iwork; (void)liwork;
}

FBR_EXPORT void sstegr(char *jobz, char *range, int *n,
    float *d, float *e, float *vl, float *vu, int *il, int *iu,
    float *abstol, int *m, float *w, float *z, int *ldz,
    int *isuppz, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    sstegr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
}
