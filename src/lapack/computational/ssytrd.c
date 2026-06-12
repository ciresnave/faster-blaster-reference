/* ssytrd - Symmetric tridiagonal reduction (single precision)
 * Mirrors dsytrd.c; reduces a real symmetric matrix to tridiagonal form
 * via Householder reflections.
 */
#include <blas_reference.h>
#include <stddef.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void ssytrd_(const char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau,
                                      float *work, int *lwork, int *info) {
    int i, j, k;
    float alpha, taui, beta, inv_beta;
    const float zero = 0.0f;
    int nn = *n;
    int ld = *lda;
    int min_lwork;
    int is_upper;

    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (ld < ((nn > 0) ? nn : 1)) {
        *info = -4;
        return;
    }
    if (*lwork == -1) {
        if (work) {
            work[0] = (float)((nn > 0) ? (nn * 32) : 1);
        }
        return;
    }
    min_lwork = (nn > 1) ? nn : 1;
    if (*lwork < min_lwork) {
        *info = -9;
        return;
    }
    is_upper = (*uplo == 'U' || *uplo == 'u');

    if (nn <= 0) {
        return;
    }

    if (nn <= 1) {
        if (nn == 1) d[0] = a[0];
        return;
    }

    if (is_upper) {
        /* Reduce using upper triangle: process columns right-to-left */
        for (i = nn - 1; i > 0; i--) {
            alpha = a[(i - 1) + i * ld];  /* A(i-1, i) */

            beta = 0.0f;
            for (j = 0; j < i; j++)
                beta += a[j + i * ld] * a[j + i * ld];
            beta = sqrtf(beta);

            if (beta > 1.0e-7f) {
                beta = (alpha < 0.0f) ? -beta : beta;
                taui = (beta - alpha) / beta;
                tau[i - 1] = taui;

                inv_beta = 1.0f / (alpha - beta);
                for (j = 0; j < i; j++)
                    a[j + i * ld] *= inv_beta;
                a[(i - 1) + i * ld] = 1.0f;

                /* Apply H from left: A(0:i, 0:i) -= tau * v * (v^T * A) */
                for (j = 0; j < i; j++) {
                    float sum = 0.0f;
                    for (k = 0; k < i; k++)
                        sum += a[k + i * ld] * a[k + j * ld];
                    for (k = 0; k < i; k++)
                        a[k + j * ld] -= taui * sum * a[k + i * ld];
                }

                /* Apply H from right */
                for (j = 0; j < i; j++) {
                    float sum = 0.0f;
                    for (k = 0; k < i; k++)
                        sum += a[j + k * ld] * a[k + i * ld];
                    for (k = 0; k < i; k++)
                        a[j + k * ld] -= taui * sum * a[k + i * ld];
                }

                d[i] = a[i + i * ld];
                e[i - 1] = beta;
            } else {
                tau[i - 1] = zero;
                d[i] = a[i + i * ld];
                e[i - 1] = zero;
            }
        }
        d[0] = a[0];
    } else {
        /* Reduce using lower triangle: process columns left-to-right */
        for (i = 0; i < nn - 1; i++) {
            alpha = a[(i + 1) + i * ld];  /* A(i+1, i) */

            beta = 0.0f;
            for (j = i + 1; j < nn; j++)
                beta += a[j + i * ld] * a[j + i * ld];
            beta = sqrtf(beta);

            if (beta > 1.0e-7f) {
                beta = (alpha < 0.0f) ? -beta : beta;
                taui = (beta - alpha) / beta;
                tau[i] = taui;

                inv_beta = 1.0f / (alpha - beta);
                for (j = i + 1; j < nn; j++)
                    a[j + i * ld] *= inv_beta;
                a[(i + 1) + i * ld] = 1.0f;

                /* Left application */
                for (j = i + 1; j < nn; j++) {
                    float sum = 0.0f;
                    for (k = i + 1; k < nn; k++)
                        sum += a[k + i * ld] * a[k + j * ld];
                    for (k = i + 1; k < nn; k++)
                        a[k + j * ld] -= taui * sum * a[k + i * ld];
                }

                /* Right application */
                for (j = i + 1; j < nn; j++) {
                    float sum = 0.0f;
                    for (k = i + 1; k < nn; k++)
                        sum += a[j + k * ld] * a[k + i * ld];
                    for (k = i + 1; k < nn; k++)
                        a[j + k * ld] -= taui * sum * a[k + i * ld];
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
