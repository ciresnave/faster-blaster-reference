/* dsytrd - Symmetric tridiagonal reduction */
#include <blas_reference.h>
#include <stddef.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void dsytrd_(char *uplo, int *n, double *a, int *lda, double *d,
                           double *e, double *tau, double *work, int *lwork, int *info) {
    int i, j, k;
    double alpha, taui, beta, inv_beta;
    const double zero = 0.0;
    int nn = *n;
    int ld = *lda;
    int is_upper = (*uplo == 'U' || *uplo == 'u');

    (void)work; (void)lwork;
    *info = 0;

    if (nn <= 1) {
        if (nn == 1) d[0] = a[0];
        return;
    }

    if (is_upper) {
        /* Reduce using upper triangle: process columns right-to-left */
        for (i = nn - 1; i > 0; i--) {
            alpha = a[(i - 1) + i * ld];  /* A(i-1, i) */

            /* Compute norm of column above diagonal */
            beta = 0.0;
            for (j = 0; j < i; j++) {
                beta += a[j + i * ld] * a[j + i * ld];
            }
            beta = sqrt(beta);

            if (beta > 1.0e-15) {
                beta = (alpha < 0.0) ? -beta : beta;
                taui = (beta - alpha) / beta;
                tau[i - 1] = taui;

                inv_beta = 1.0 / (alpha - beta);
                for (j = 0; j < i; j++) {
                    a[j + i * ld] *= inv_beta;
                }
                a[(i - 1) + i * ld] = 1.0;

                /* Apply H from left: A(0:i, 0:i) -= tau * v * (v^T * A) */
                for (j = 0; j < i; j++) {
                    double sum = 0.0;
                    for (k = 0; k < i; k++) {
                        sum += a[k + i * ld] * a[k + j * ld];
                    }
                    for (k = 0; k < i; k++) {
                        a[k + j * ld] -= taui * sum * a[k + i * ld];
                    }
                }

                /* Apply H from right: A(0:i, 0:i) -= (A * v) * tau * v^T */
                for (j = 0; j < i; j++) {
                    double sum = 0.0;
                    for (k = 0; k < i; k++) {
                        sum += a[j + k * ld] * a[k + i * ld];
                    }
                    for (k = 0; k < i; k++) {
                        a[j + k * ld] -= taui * sum * a[k + i * ld];
                    }
                }

                d[i] = a[i + i * ld];
                e[i] = beta;
            } else {
                tau[i - 1] = zero;
                d[i] = a[i + i * ld];
                e[i] = zero;
            }
        }
        d[0] = a[0];
    } else {
        /* Reduce using lower triangle: process columns left-to-right */
        for (i = 0; i < nn - 1; i++) {
            alpha = a[(i + 1) + i * ld];  /* A(i+1, i) */

            beta = 0.0;
            for (j = i + 1; j < nn; j++) {
                beta += a[j + i * ld] * a[j + i * ld];
            }
            beta = sqrt(beta);

            if (beta > 1.0e-15) {
                beta = (alpha < 0.0) ? -beta : beta;
                taui = (beta - alpha) / beta;
                tau[i] = taui;

                inv_beta = 1.0 / (alpha - beta);
                for (j = i + 1; j < nn; j++) {
                    a[j + i * ld] *= inv_beta;
                }
                a[(i + 1) + i * ld] = 1.0;

                /* Left application */
                for (j = i + 1; j < nn; j++) {
                    double sum = 0.0;
                    for (k = i + 1; k < nn; k++) {
                        sum += a[k + i * ld] * a[k + j * ld];
                    }
                    for (k = i + 1; k < nn; k++) {
                        a[k + j * ld] -= taui * sum * a[k + i * ld];
                    }
                }

                /* Right application */
                for (j = i + 1; j < nn; j++) {
                    double sum = 0.0;
                    for (k = i + 1; k < nn; k++) {
                        sum += a[j + k * ld] * a[k + i * ld];
                    }
                    for (k = i + 1; k < nn; k++) {
                        a[j + k * ld] -= taui * sum * a[k + i * ld];
                    }
                }

                d[i] = a[i + i * ld];
                e[i] = beta;
            } else {
                tau[i] = zero;
                d[i] = a[i + i * ld];
                e[i] = zero;
            }
        }
        d[nn - 1] = a[(nn - 1) + (nn - 1) * ld];
    }
}
