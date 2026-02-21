#include "../include/complex_math_builtins.h"
/* DORMTR - Apply orthogonal transformation from reduction (double precision) */
int dormtr_ref(char side, char uplo, char trans, int m, int n, double *a, int lda, const double *tau,
               double *c, int ldc, double *work, int lwork, int *info)
{
    int i, j, k;
    double alpha, temp;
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

    /* Quick return */
    if (m == 0 || n == 0) {
        return 0;
    }

    /* Apply transformations */
    if (side == 'L' || side == 'l') {
        if (uplo == 'U' || uplo == 'u') {
            for (k = nq - 2; k >= 0; k--) {
                alpha = a[k + (k+1)*lda];
                a[k + (k+1)*lda] = 1.0;

                if (tau[k] != 0.0) {
                    for (j = 0; j < nc; j++) {
                        temp = 0.0;
                        for (i = k + 1; i < m; i++) {
                            temp += a[i + k*lda] * c[i + j*ldc];
                        }
                        temp *= tau[k];
                        for (i = k + 1; i < m; i++) {
                            c[i + j*ldc] -= temp * a[i + k*lda];
                        }
                    }
                }
                a[k + (k+1)*lda] = alpha;
            }
        } else {
            for (k = 0; k < nq - 1; k++) {
                alpha = a[k + (k+1)*lda];
                a[k + (k+1)*lda] = 1.0;

                if (tau[k] != 0.0) {
                    for (j = 0; j < nc; j++) {
                        temp = 0.0;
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
        if (uplo == 'U' || uplo == 'u') {
            for (k = 0; k < nq - 1; k++) {
                alpha = a[k + (k+1)*lda];
                a[k + (k+1)*lda] = 1.0;

                if (tau[k] != 0.0) {
                    for (i = 0; i < m; i++) {
                        temp = 0.0;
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
                a[k + (k+1)*lda] = 1.0;

                if (tau[k] != 0.0) {
                    for (i = 0; i < m; i++) {
                        temp = 0.0;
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


