#include "../include/complex_math_builtins.h"
#include <string.h>

/* DSYTRD - Reduce a real symmetric matrix to tridiagonal form (double precision) */
void dsytrd_ref(char uplo, int n, double *a, int lda, double *d, double *e, double *tau, double *work, int lwork,
                int *info) {
    int i, j, k;
    double alpha, taui;
    double beta;
    double zero = 0.0, one = 1.0;

    *info = 0;
    if (n <= 1)
        return;

    /* Reduce to tridiagonal form - upper triangle */
    if (uplo == 'U' || uplo == 'u') {
        for (i = n - 1; i > 0; i--) {
            /* Generate Householder vector to annihilate A(1:i-1,i) */
            alpha = a[i - 1 + i * lda];

            /* Norm calculation for Householder */
            beta = 0.0;
            for (j = 0; j < i; j++) {
                beta += a[j + i * lda] * a[j + i * lda];
            }
            beta = sqrt(beta + alpha * alpha);

            if (beta > 1.0e-15) {
                beta = (alpha < 0.0) ? -beta : beta;
                taui = (beta - alpha) / beta;

                tau[i - 1] = taui;

                /* Scale vector */
                double inv_beta = 1.0 / (alpha - beta);
                for (j = 0; j < i; j++) {
                    a[j + i * lda] *= inv_beta;
                }
                a[i - 1 + i * lda] = 1.0;

                /* Apply left transformation: A := (I - tau*v*v^T)*A */
                for (j = 0; j < i; j++) {
                    double sum = 0.0;
                    for (k = 0; k < i; k++) {
                        sum += a[k + i * lda] * a[k + j * lda];
                    }
                    for (k = 0; k < i; k++) {
                        a[k + j * lda] -= taui * sum * a[k + i * lda];
                    }
                }

                /* Apply right transformation: A := A*(I - tau*v*v^T) */
                for (j = 0; j < i; j++) {
                    double sum = 0.0;
                    for (k = 0; k < i; k++) {
                        sum += a[j + k * lda] * a[k + i * lda];
                    }
                    for (k = 0; k < i; k++) {
                        a[j + k * lda] -= taui * sum * a[k + i * lda];
                    }
                }

                d[i] = a[i + i * lda];
                e[i] = beta;
            } else {
                tau[i - 1] = zero;
                d[i] = a[i + i * lda];
                e[i] = zero;
            }
        }
        d[0] = a[0];
    }
    /* Reduce to tridiagonal form - lower triangle */
    else {
        for (i = 0; i < n - 1; i++) {
            /* Generate Householder vector to annihilate A(i+2:n,i) */
            alpha = a[i + 1 + i * lda];

            /* Norm calculation */
            beta = 0.0;
            for (j = i + 1; j < n; j++) {
                beta += a[j + i * lda] * a[j + i * lda];
            }
            beta = sqrt(beta + alpha * alpha);

            if (beta > 1.0e-15) {
                beta = (alpha < 0.0) ? -beta : beta;
                taui = (beta - alpha) / beta;

                tau[i] = taui;

                /* Scale vector */
                double inv_beta = 1.0 / (alpha - beta);
                for (j = i + 1; j < n; j++) {
                    a[j + i * lda] *= inv_beta;
                }
                a[i + 1 + i * lda] = 1.0;

                /* Apply left transformation */
                for (j = i + 1; j < n; j++) {
                    double sum = 0.0;
                    for (k = i + 1; k < n; k++) {
                        sum += a[k + i * lda] * a[k + j * lda];
                    }
                    for (k = i + 1; k < n; k++) {
                        a[k + j * lda] -= taui * sum * a[k + i * lda];
                    }
                }

                /* Apply right transformation */
                for (j = i + 1; j < n; j++) {
                    double sum = 0.0;
                    for (k = i + 1; k < n; k++) {
                        sum += a[j + k * lda] * a[k + i * lda];
                    }
                    for (k = i + 1; k < n; k++) {
                        a[j + k * lda] -= taui * sum * a[k + i * lda];
                    }
                }

                d[i] = a[i + i * lda];
                e[i] = beta;
            } else {
                tau[i] = zero;
                d[i] = a[i + i * lda];
                e[i] = zero;
            }
        }
        d[n - 1] = a[n - 1 + (n - 1) * lda];
    }
}


