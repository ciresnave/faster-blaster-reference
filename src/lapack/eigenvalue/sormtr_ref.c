#include "../include/complex_math_builtins.h"
/* SORMTR - Apply orthogonal transformation from reduction (single precision) */
int sormtr_ref(char side, char uplo, char trans, int m, int n, const float *a, int lda, const float *tau,
               float *c, int ldc, float *work, int lwork, int *info)
{
    int i, j, k;
    float h, alpha, temp;
    int nq, nc;

    *info = 0;

    /* Validate inputs */
    if ((side != 'L' && side != 'R') || (uplo != 'U' && uplo != 'L') ||
        (trans != 'N' && trans != 'T')) {
        *info = -1;
        return *info;
    }

    if (lda < 1 || ldc < 1) {
        *info = -1;
        return *info;
    }

    /* Determine dimensions */
    nq = (side == 'L' || side == 'l') ? m : n;
    nc = (side == 'L' || side == 'l') ? n : m;

    if (lda < nq) {
        *info = -6;
        return *info;
    }

    if (ldc < m) {
        *info = -9;
        return *info;
    }

    /* Quick return if m=0 or n=0 */
    if (m == 0 || n == 0) {
        return 0;
    }

    /* Apply Householder reflections from SYTRD/SGEHRD */
    if (side == 'L' || side == 'l') {
        /* Apply from left: C := Q^H * C (Hermitian property for real) */
        if (uplo == 'U' || uplo == 'u') {
            /* Upper reduction: apply reflections from m-2 down to 0 */
            for (k = nq - 2; k >= 0; k--) {
                /* Compute v = [a(k+1, k); a(k+2, k); ... ; a(m-1, k)] */
                alpha = a[k + (k+1)*lda];
                a[k + (k+1)*lda] = 1.0f;  /* Set implicit 1 in vector */

                /* Compute H * C where H = I - tau*v*v^T */
                if (tau[k] != 0.0f) {
                    for (j = 0; j < nc; j++) {
                        /* Compute dot product v^T * C_j */
                        temp = 0.0f;
                        for (i = k + 1; i < m; i++) {
                            temp += a[i + k*lda] * c[i + j*ldc];
                        }
                        temp *= tau[k];

                        /* Update C_j -= temp * v */
                        for (i = k + 1; i < m; i++) {
                            c[i + j*ldc] -= temp * a[i + k*lda];
                        }
                    }
                }
                a[k + (k+1)*lda] = alpha;  /* Restore original value */
            }
        } else {
            /* Lower reduction: apply reflections from 0 to m-2 */
            for (k = 0; k < nq - 1; k++) {
                /* Compute v = [a(k, k); a(k+1, k); ... ; a(m-1, k)] */
                alpha = a[k + (k+1)*lda];
                a[k + (k+1)*lda] = 1.0f;

                if (tau[k] != 0.0f) {
                    for (j = 0; j < nc; j++) {
                        temp = 0.0f;
                        for (i = k; i < m; i++) {
                            temp += a[i + k*lda] * c[i + j*ldc];
                        }
                        temp *= tau[k];
                        for (i = k; i < m; i++) {
                            c[i + j*ldc] -= temp * a[i + k*lda];
                        }
                    }
                }
                a[k + (k+1)*lda] = alpha;
            }
        }
    } else {
        /* Apply from right: C := C * Q^H */
        if (uplo == 'U' || uplo == 'u') {
            for (k = 0; k < nq - 1; k++) {
                alpha = a[k + (k+1)*lda];
                a[k + (k+1)*lda] = 1.0f;

                if (tau[k] != 0.0f) {
                    for (i = 0; i < m; i++) {
                        temp = 0.0f;
                        for (j = k + 1; j < nq; j++) {
                            temp += c[i + j*ldc] * a[j + k*lda];
                        }
                        temp *= tau[k];
                        for (j = k + 1; j < nq; j++) {
                            c[i + j*ldc] -= temp * a[j + k*lda];
                        }
                    }
                }
                a[k + (k+1)*lda] = alpha;
            }
        } else {
            for (k = nq - 2; k >= 0; k--) {
                alpha = a[k + (k+1)*lda];
                a[k + (k+1)*lda] = 1.0f;

                if (tau[k] != 0.0f) {
                    for (i = 0; i < m; i++) {
                        temp = 0.0f;
                        for (j = k; j < nq; j++) {
                            temp += c[i + j*ldc] * a[j + k*lda];
                        }
                        temp *= tau[k];
                        for (j = k; j < nq; j++) {
                            c[i + j*ldc] -= temp * a[j + k*lda];
                        }
                    }
                }
                a[k + (k+1)*lda] = alpha;
            }
        }
    }

    return 0;
}


