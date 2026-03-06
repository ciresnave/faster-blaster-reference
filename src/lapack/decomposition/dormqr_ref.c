#include "../include/complex_math_builtins.h"
/**
 * DORMQR - Apply orthogonal matrix Q from QR factorization (double precision)
 * Computes C := Q*C or C^T*C or C*Q or C*Q^T
 * Row-major storage: A[row r, col c] at a[r*lda+c]; C[row r, col c] at c[r*ldc+c].
 * Householder vectors from dgeqrf_ref are stored in columns of A (row-major).
 */
int dormqr_ref(const char *side, const char *trans, int m, int n, int k,
               const double *a, int lda, const double *tau, double *c, int ldc,
               double *work, int lwork, int *info) {
    (void)work; (void)lwork;
    if (m < 0) { *info = -3; return -3; }
    if (n < 0) { *info = -4; return -4; }
    if (k < 0) { *info = -5; return -5; }
    if (lda < ((k > 1) ? k : 1)) { *info = -7; return -7; }
    if (ldc < ((n > 1) ? n : 1)) { *info = -10; return -10; }

    *info = 0;

    if (*side == 'L') {
        if (*trans == 'N') {
            /* C := Q*C — apply H(k)..H(1) in reverse */
            for (int i = k - 1; i >= 0; i--) {
                double tau_i = tau[i];
                if (tau_i == 0.0) { continue; }
                for (int j = 0; j < n; j++) {
                    double dot = c[i*ldc + j];
                    for (int r = i + 1; r < m; r++) {
                        dot += a[r*lda + i] * c[r*ldc + j];
                    }
                    double fac = tau_i * dot;
                    c[i*ldc + j] -= fac;
                    for (int r = i + 1; r < m; r++) {
                        c[r*ldc + j] -= fac * a[r*lda + i];
                    }
                }
            }
        } else {
            /* C := Q^T*C — apply H(1)..H(k) in order */
            for (int i = 0; i < k; i++) {
                double tau_i = tau[i];
                if (tau_i == 0.0) { continue; }
                for (int j = 0; j < n; j++) {
                    double dot = c[i*ldc + j];
                    for (int r = i + 1; r < m; r++) {
                        dot += a[r*lda + i] * c[r*ldc + j];
                    }
                    double fac = tau_i * dot;
                    c[i*ldc + j] -= fac;
                    for (int r = i + 1; r < m; r++) {
                        c[r*ldc + j] -= fac * a[r*lda + i];
                    }
                }
            }
        }
    } else {
        /* SIDE='R': C := C*Q or C*Q^T; A is n×k */
        if (*trans == 'N') {
            /* C := C*Q — forward order */
            for (int i = 0; i < k; i++) {
                double tau_i = tau[i];
                if (tau_i == 0.0) { continue; }
                for (int r = 0; r < m; r++) {
                    double dot = c[r*ldc + i];
                    for (int s = i + 1; s < n; s++) {
                        dot += c[r*ldc + s] * a[s*lda + i];
                    }
                    double fac = tau_i * dot;
                    c[r*ldc + i] -= fac;
                    for (int s = i + 1; s < n; s++) {
                        c[r*ldc + s] -= fac * a[s*lda + i];
                    }
                }
            }
        } else {
            /* C := C*Q^T — reverse order */
            for (int i = k - 1; i >= 0; i--) {
                double tau_i = tau[i];
                if (tau_i == 0.0) { continue; }
                for (int r = 0; r < m; r++) {
                    double dot = c[r*ldc + i];
                    for (int s = i + 1; s < n; s++) {
                        dot += c[r*ldc + s] * a[s*lda + i];
                    }
                    double fac = tau_i * dot;
                    c[r*ldc + i] -= fac;
                    for (int s = i + 1; s < n; s++) {
                        c[r*ldc + s] -= fac * a[s*lda + i];
                    }
                }
            }
        }
    }

    return 0;
}
