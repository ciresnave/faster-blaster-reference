#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZGETRF - LU factorization of complex double-precision matrix with partial pivoting */
LAPACK_KERNEL FBR_EXPORT void zgetrf_(int *m, int *n, double _Complex *a, int *lda,
    int *ipiv, int *info) {
    int m_val;
    int n_val;
    int lda_val;
    int minmn;

    if (!m || !n || !lda || !info) {
        return;
    }

    m_val = *m;
    n_val = *n;
    lda_val = *lda;
    minmn = (m_val < n_val) ? m_val : n_val;
    *info = 0;
    if (m_val < 0) { *info = -1; return; }
    if (n_val < 0) { *info = -2; return; }
    if (lda_val < ((m_val > 0) ? m_val : 1)) {
        *info = -4;
        return;
    }
    if (m_val == 0 || n_val == 0) return;
    if (!a || !ipiv)
        return;

    for (int k = 0; k < minmn; k++) {
        int ipiv_k = k;
        double pr = __real__(a[k + k*lda_val]), pi = __imag__(a[k + k*lda_val]);
        double pivot_sq = pr*pr + pi*pi;
        for (int i = k+1; i < m_val; i++) {
            double ar = __real__(a[i + k*lda_val]), ai = __imag__(a[i + k*lda_val]);
            double sq = ar*ar + ai*ai;
            if (sq > pivot_sq) { ipiv_k = i; pivot_sq = sq; }
        }
        ipiv[k] = ipiv_k + 1;
        if (pivot_sq == 0.0) {
            if (*info == 0) *info = k + 1;
            continue;
        }
        if (ipiv_k != k) {
            for (int j = 0; j < n_val; j++) {
                double _Complex tmp = a[k + j*lda_val];
                a[k + j*lda_val] = a[ipiv_k + j*lda_val];
                a[ipiv_k + j*lda_val] = tmp;
            }
        }
        double dr = __real__(a[k + k*lda_val]), di = __imag__(a[k + k*lda_val]);
        double denom = dr*dr + di*di;
        double inv_r = dr/denom, inv_i = -di/denom;
        for (int i = k+1; i < m_val; i++) {
            double xr = __real__(a[i + k*lda_val]), xi = __imag__(a[i + k*lda_val]);
            __real__(a[i + k*lda_val]) = xr*inv_r - xi*inv_i;
            __imag__(a[i + k*lda_val]) = xr*inv_i + xi*inv_r;
        }
        for (int j = k+1; j < n_val; j++) {
            double akjr = __real__(a[k + j*lda_val]), akji = __imag__(a[k + j*lda_val]);
            for (int i = k+1; i < m_val; i++) {
                double lr = __real__(a[i + k*lda_val]), li = __imag__(a[i + k*lda_val]);
                __real__(a[i + j*lda_val]) -= lr*akjr - li*akji;
                __imag__(a[i + j*lda_val]) -= lr*akji + li*akjr;
            }
        }
    }
}
