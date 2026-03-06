#include "../include/complex_math_builtins.h"
/**
 * SORMQR - Apply orthogonal matrix Q from QR factorization (single precision)
 * Computes C := Q*C or C^T*C or C*Q or C*Q^T
 * Row-major storage: A[row r, col c] at a[r*lda+c]; C[row r, col c] at c[r*ldc+c].
 * Householder vectors from sgeqrf_ref are stored in columns of A (row-major).
 */
int sormqr_ref(const char *side, const char *trans, int m, int n, int k,
               const float *a, int lda, const float *tau, float *c, int ldc,
               float *work, int lwork, int *info) {
    (void)work; (void)lwork;  /* workspace not needed for scalar reference */
    if (m < 0) { *info = -3; return -3; }
    if (n < 0) { *info = -4; return -4; }
    if (k < 0) { *info = -5; return -5; }
    /* Row-major lda check: A is m×k (SIDE='L') or n×k (SIDE='R'); lda >= k */
    if (lda < ((k > 1) ? k : 1)) { *info = -7; return -7; }
    /* Row-major ldc check: C is m×n; ldc >= n */
    if (ldc < ((n > 1) ? n : 1)) { *info = -10; return -10; }

    *info = 0;

    /* Apply Q from left side: C := Q*C or Q^T*C
     * A stores Householder vectors in columns (row-major stride lda).
     * v_i[r] = a[r*lda + i] for r = i..m-1; v_i[i] implicitly 1.
     */
    if (*side == 'L') {
        if (*trans == 'N') {
            /* C := Q*C = H(1)*H(2)*...*H(k)*C — apply in reverse order */
            for (int i = k - 1; i >= 0; i--) {
                float tau_i = tau[i];
                if (tau_i == 0.0f) continue;
                /* For each column j of C: c_j := c_j - tau * v * (v^T * c_j) */
                for (int j = 0; j < n; j++) {
                    /* dot = v^T * c_j: v[i]=1, v[r]=a[r*lda+i] for r>i */
                    float dot = c[i*ldc + j];
                    for (int r = i + 1; r < m; r++)
                        dot += a[r*lda + i] * c[r*ldc + j];
                    float fac = tau_i * dot;
                    c[i*ldc + j] -= fac;
                    for (int r = i + 1; r < m; r++)
                        c[r*ldc + j] -= fac * a[r*lda + i];
                }
            }
        } else {
            /* C := Q^T*C = H(k)*...*H(2)*H(1)*C — apply in forward order */
            for (int i = 0; i < k; i++) {
                float tau_i = tau[i];
                if (tau_i == 0.0f) continue;
                for (int j = 0; j < n; j++) {
                    float dot = c[i*ldc + j];
                    for (int r = i + 1; r < m; r++)
                        dot += a[r*lda + i] * c[r*ldc + j];
                    float fac = tau_i * dot;
                    c[i*ldc + j] -= fac;
                    for (int r = i + 1; r < m; r++)
                        c[r*ldc + j] -= fac * a[r*lda + i];
                }
            }
        }
    } else {
        /* Apply Q from right side: C := C*Q or C*Q^T
         * A is n×k; v_i[s] = a[s*lda+i] for s=i..n-1; v_i[i] implicitly 1.
         */
        if (*trans == 'N') {
            /* C := C*Q = C*H(1)*H(2)*...*H(k) — forward order */
            for (int i = 0; i < k; i++) {
                float tau_i = tau[i];
                if (tau_i == 0.0f) continue;
                /* For each row r of C: c_r := c_r - tau * (c_r * v) * v^T */
                for (int r = 0; r < m; r++) {
                    float dot = c[r*ldc + i];
                    for (int s = i + 1; s < n; s++)
                        dot += c[r*ldc + s] * a[s*lda + i];
                    float fac = tau_i * dot;
                    c[r*ldc + i] -= fac;
                    for (int s = i + 1; s < n; s++)
                        c[r*ldc + s] -= fac * a[s*lda + i];
                }
            }
        } else {
            /* C := C*Q^T = C*H(k)*...*H(1) — reverse order */
            for (int i = k - 1; i >= 0; i--) {
                float tau_i = tau[i];
                if (tau_i == 0.0f) continue;
                for (int r = 0; r < m; r++) {
                    float dot = c[r*ldc + i];
                    for (int s = i + 1; s < n; s++)
                        dot += c[r*ldc + s] * a[s*lda + i];
                    float fac = tau_i * dot;
                    c[r*ldc + i] -= fac;
                    for (int s = i + 1; s < n; s++)
                        c[r*ldc + s] -= fac * a[s*lda + i];
                }
            }
        }
    }

    return 0;
}
