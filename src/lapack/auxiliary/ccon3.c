/**
 * @file ccon3.c
 * @brief CCON3 - Estimate reciprocal of the complex infinity-norm condition number
 */

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include <blas_reference.h>

static float _Complex fb_ccon3_make(float real_part, float imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static float fb_ccon3_abs1(float _Complex value) {
    return fabsf(crealf(value)) + fabsf(cimagf(value));
}

static float _Complex fb_ccon3_divide(float _Complex numerator, float _Complex denominator) {
    const float denominator_real = crealf(denominator);
    const float denominator_imag = cimagf(denominator);
    const float denominator_norm = (denominator_real * denominator_real) + (denominator_imag * denominator_imag);
    const float numerator_real = crealf(numerator);
    const float numerator_imag = cimagf(numerator);

    return fb_ccon3_make(((numerator_real * denominator_real) + (numerator_imag * denominator_imag)) / denominator_norm,
                         ((numerator_imag * denominator_real) - (numerator_real * denominator_imag)) /
                             denominator_norm);
}

static float _Complex fb_ccon3_multiply(float _Complex left, float _Complex right) {
    const float left_real = crealf(left);
    const float left_imag = cimagf(left);
    const float right_real = crealf(right);
    const float right_imag = cimagf(right);

    return fb_ccon3_make((left_real * right_real) - (left_imag * right_imag),
                         (left_real * right_imag) + (left_imag * right_real));
}

static float fb_ccon3_inverse_infnorm(int n, const float _Complex *a, int lda, int *info) {
    const int width = 2 * n;
    float _Complex *work = (float _Complex *)malloc((size_t)n * (size_t)width * sizeof(float _Complex));
    float inverse_norm = 0.0F;

    if (work == NULL) {
        *info = -6;
        return 0.0F;
    }

    for (int row = 0; row < n; ++row) {
        for (int column = 0; column < n; ++column) {
            work[(row * width) + column] = a[row + (column * lda)];
            work[(row * width) + (n + column)] =
                (row == column) ? fb_ccon3_make(1.0F, 0.0F) : fb_ccon3_make(0.0F, 0.0F);
        }
    }

    for (int pivot_column = 0; pivot_column < n; ++pivot_column) {
        int pivot_row = pivot_column;
        float pivot_value = fb_ccon3_abs1(work[(pivot_row * width) + pivot_column]);

        for (int candidate = pivot_column + 1; candidate < n; ++candidate) {
            const float candidate_value = fb_ccon3_abs1(work[(candidate * width) + pivot_column]);

            if (candidate_value > pivot_value) {
                pivot_value = candidate_value;
                pivot_row = candidate;
            }
        }

        if (pivot_value <= FLT_MIN) {
            free(work);
            return 0.0F;
        }

        if (pivot_row != pivot_column) {
            for (int column = 0; column < width; ++column) {
                const float _Complex temp = work[(pivot_row * width) + column];

                work[(pivot_row * width) + column] = work[(pivot_column * width) + column];
                work[(pivot_column * width) + column] = temp;
            }
        }

        const float _Complex pivot = work[(pivot_column * width) + pivot_column];
        for (int column = 0; column < width; ++column) {
            work[(pivot_column * width) + column] = fb_ccon3_divide(work[(pivot_column * width) + column], pivot);
        }

        for (int row = 0; row < n; ++row) {
            if (row == pivot_column) {
                continue;
            }

            const float _Complex factor = work[(row * width) + pivot_column];
            if (fb_ccon3_abs1(factor) == 0.0F) {
                continue;
            }

            for (int column = 0; column < width; ++column) {
                work[(row * width) + column] -= fb_ccon3_multiply(factor, work[(pivot_column * width) + column]);
            }
        }
    }

    for (int row = 0; row < n; ++row) {
        float row_sum = 0.0F;

        for (int column = 0; column < n; ++column) {
            row_sum += fb_ccon3_abs1(work[(row * width) + (n + column)]);
        }

        if (row_sum > inverse_norm) {
            inverse_norm = row_sum;
        }
    }

    free(work);
    return inverse_norm;
}

LAPACK_AUX FBR_EXPORT void ccon3_(int *n, float _Complex *a, int *lda, float *anorm, float *rcond, int *info) {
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

    const float inverse_norm = fb_ccon3_inverse_infnorm(*n, a, *lda, info);
    if (*info != 0 || inverse_norm <= 0.0F) {
        *rcond = 0.0F;
        return;
    }

    *rcond = 1.0F / ((*anorm) * inverse_norm);
    if (*rcond > 1.0F) {
        *rcond = 1.0F;
    }
}
