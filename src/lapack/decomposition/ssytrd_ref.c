#include "../include/complex_math_builtins.h"
#include <string.h>

/* SSYTRD - Reduce a real symmetric matrix to tridiagonal form */
void ssytrd_ref(char uplo, int n, float *a, int lda, float *d, float *e, float *tau, float *work, int lwork,
                int *info) {
    int i, j, k, nb;
    float alpha, taui;
    float one = 1.0f, zero = 0.0f;
    float beta;

    *info = 0;
    if (n <= 1) {
        if (n == 1)
            d[0] = a[0];   /* sole diagonal element */
        return;
    }

    /* Workspace dimension check */
    nb = 64; /* Using fixed block size */
    if (work == NULL || lwork < 2 * n) {
        *info = -7;
        return;
    }

    /* Reduce to tridiagonal form - upper triangle */
    if (uplo == 'U' || uplo == 'u') {
        for (i = n - 1; i > 0; i--) {
            /* Generate Householder vector to annihilate A(1:i-1,i) */
            alpha = a[i - 1 + i * lda];

            /* Simple norm calculation for Householder */
            beta = 0.0f;
            for (j = 0; j < i; j++) {
                beta += a[j + i * lda] * a[j + i * lda];
            }
            beta = sqrtf(beta + alpha * alpha);

            if (beta > 1.0e-10f) {
                beta = (alpha < 0.0f) ? -beta : beta;
                taui = (beta - alpha) / beta;

                tau[i - 1] = taui;

                /* Scale vector */
                float inv_beta = 1.0f / (alpha - beta);
                for (j = 0; j < i; j++) {
                    a[j + i * lda] *= inv_beta;
                }
                a[i - 1 + i * lda] = 1.0f;

                /* Apply left transformation: A := (I - tau*v*v^T)*A */
                for (j = 0; j < i; j++) {
                    float sum = 0.0f;
                    for (k = 0; k < i; k++) {
                        sum += a[k + i * lda] * a[k + j * lda];
                    }
                    for (k = 0; k < i; k++) {
                        a[k + j * lda] -= taui * sum * a[k + i * lda];
                    }
                }

                /* Apply right transformation: A := A*(I - tau*v*v^T) */
                for (j = 0; j < i; j++) {
                    float sum = 0.0f;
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

            /* Simple norm calculation */
            beta = 0.0f;
            for (j = i + 1; j < n; j++) {
                beta += a[j + i * lda] * a[j + i * lda];
            }
            beta = sqrtf(beta + alpha * alpha);

            if (beta > 1.0e-10f) {
                beta = (alpha < 0.0f) ? -beta : beta;
                taui = (beta - alpha) / beta;

                tau[i] = taui;

                /* Scale vector */
                float inv_beta = 1.0f / (alpha - beta);
                for (j = i + 1; j < n; j++) {
                    a[j + i * lda] *= inv_beta;
                }
                a[i + 1 + i * lda] = 1.0f;

                /* Apply left transformation */
                for (j = i + 1; j < n; j++) {
                    float sum = 0.0f;
                    for (k = i + 1; k < n; k++) {
                        sum += a[k + i * lda] * a[k + j * lda];
                    }
                    for (k = i + 1; k < n; k++) {
                        a[k + j * lda] -= taui * sum * a[k + i * lda];
                    }
                }

                /* Apply right transformation */
                for (j = i + 1; j < n; j++) {
                    float sum = 0.0f;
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

    return;
}


