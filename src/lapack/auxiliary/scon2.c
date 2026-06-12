/**
 * @file scon2.c
 * @brief SCON2 - Estimate reciprocal of the 2-norm condition number
 */

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include <blas_reference.h>

static void fb_scon2_build_gram(int n, const float *a, int lda, float *gram) {
    for (int column_i = 0; column_i < n; ++column_i) {
        for (int column_j = column_i; column_j < n; ++column_j) {
            float entry = 0.0F;

            for (int row = 0; row < n; ++row) {
                entry += a[row + (column_i * lda)] * a[row + (column_j * lda)];
            }

            gram[(column_i * n) + column_j] = entry;
            gram[(column_j * n) + column_i] = entry;
        }
    }
}

static void fb_scon2_jacobi_diagonalize(int n, float *matrix) {
    const float tolerance = 64.0F * FLT_EPSILON;
    const int max_sweeps = 64 * ((n > 1) ? n : 1);

    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        float max_offdiag = 0.0F;

        for (int row = 0; row < n; ++row) {
            for (int column = row + 1; column < n; ++column) {
                const float offdiag = fabsf(matrix[(row * n) + column]);

                if (offdiag > max_offdiag) {
                    max_offdiag = offdiag;
                }
            }
        }

        if (max_offdiag <= tolerance) {
            break;
        }

        for (int p = 0; p < n - 1; ++p) {
            for (int q = p + 1; q < n; ++q) {
                const float app = matrix[(p * n) + p];
                const float aqq = matrix[(q * n) + q];
                const float apq = matrix[(p * n) + q];
                const float scale = fabsf(app) + fabsf(aqq) + 1.0F;

                if (fabsf(apq) <= tolerance * scale) {
                    matrix[(p * n) + q] = 0.0F;
                    matrix[(q * n) + p] = 0.0F;
                    continue;
                }

                const float tau = (aqq - app) / (2.0F * apq);
                const float t = (tau == 0.0F) ? 1.0F : copysignf(1.0F, tau) / (fabsf(tau) + sqrtf(1.0F + (tau * tau)));
                const float cosine = 1.0F / sqrtf(1.0F + (t * t));
                const float sine = t * cosine;

                for (int k = 0; k < n; ++k) {
                    if (k == p || k == q) {
                        continue;
                    }

                    const float mkp = matrix[(k * n) + p];
                    const float mkq = matrix[(k * n) + q];
                    const float new_kp = (cosine * mkp) - (sine * mkq);
                    const float new_kq = (sine * mkp) + (cosine * mkq);

                    matrix[(k * n) + p] = new_kp;
                    matrix[(p * n) + k] = new_kp;
                    matrix[(k * n) + q] = new_kq;
                    matrix[(q * n) + k] = new_kq;
                }

                matrix[(p * n) + p] = app - (t * apq);
                matrix[(q * n) + q] = aqq + (t * apq);
                matrix[(p * n) + q] = 0.0F;
                matrix[(q * n) + p] = 0.0F;
            }
        }
    }
}

static float fb_scon2_smallest_singular_value(int n, const float *a, int lda, int *info) {
    float *gram = NULL;
    float lambda_min = FLT_MAX;

    gram = (float *)malloc((size_t)n * (size_t)n * sizeof(float));
    if (gram == NULL) {
        *info = -6;
        return 0.0F;
    }

    fb_scon2_build_gram(n, a, lda, gram);
    fb_scon2_jacobi_diagonalize(n, gram);

    for (int index = 0; index < n; ++index) {
        float eigenvalue = gram[(index * n) + index];

        if (eigenvalue < 0.0F && eigenvalue > -(1024.0F * FLT_EPSILON)) {
            eigenvalue = 0.0F;
        }
        if (eigenvalue < lambda_min) {
            lambda_min = eigenvalue;
        }
    }

    free(gram);

    if (lambda_min <= 0.0F) {
        return 0.0F;
    }

    return sqrtf(lambda_min);
}

LAPACK_AUX FBR_EXPORT void scon2_(int *n, float *a, int *lda, float *anorm, float *rcond, int *info) {
    if (rcond == NULL || info == NULL || n == NULL || lda == NULL || anorm == NULL) {
        return;
    }

    *info = 0;
    *rcond = 0.0F;

    if (*n < 0) {
        *info = -1;
        return;
    }
    if (*n == 0) {
        *rcond = 1.0F;
        return;
    }
    if (a == NULL) {
        *info = -2;
        return;
    }
    if (*lda < *n) {
        *info = -3;
        return;
    }
    if (*anorm <= 0.0F) {
        return;
    }

    const float sigma_min = fb_scon2_smallest_singular_value(*n, a, *lda, info);
    if (*info != 0 || sigma_min <= 0.0F) {
        *rcond = 0.0F;
        return;
    }

    *rcond = sigma_min / (*anorm);
    if (*rcond > 1.0F) {
        *rcond = 1.0F;
    }
}
