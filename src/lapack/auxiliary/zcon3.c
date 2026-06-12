/**
 * @file zcon3.c
 * @brief ZCON3 - Estimate reciprocal of the complex infinity-norm condition number
 */

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include <blas_reference.h>

static double _Complex fb_zcon3_make(double real_part, double imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static double fb_zcon3_abs1(double _Complex value) {
    return fabs(creal(value)) + fabs(cimag(value));
}

static double _Complex fb_zcon3_divide(double _Complex numerator, double _Complex denominator) {
    const double denominator_real = creal(denominator);
    const double denominator_imag = cimag(denominator);
    const double denominator_norm = (denominator_real * denominator_real) + (denominator_imag * denominator_imag);
    const double numerator_real = creal(numerator);
    const double numerator_imag = cimag(numerator);

    return fb_zcon3_make(((numerator_real * denominator_real) + (numerator_imag * denominator_imag)) / denominator_norm,
                         ((numerator_imag * denominator_real) - (numerator_real * denominator_imag)) /
                             denominator_norm);
}

static double _Complex fb_zcon3_multiply(double _Complex left, double _Complex right) {
    const double left_real = creal(left);
    const double left_imag = cimag(left);
    const double right_real = creal(right);
    const double right_imag = cimag(right);

    return fb_zcon3_make((left_real * right_real) - (left_imag * right_imag),
                         (left_real * right_imag) + (left_imag * right_real));
}

static double fb_zcon3_inverse_infnorm(int n, const double _Complex *a, int lda, int *info) {
    const int width = 2 * n;
    double _Complex *work = (double _Complex *)malloc((size_t)n * (size_t)width * sizeof(double _Complex));
    double inverse_norm = 0.0;

    if (work == NULL) {
        *info = -6;
        return 0.0;
    }

    for (int row = 0; row < n; ++row) {
        for (int column = 0; column < n; ++column) {
            work[(row * width) + column] = a[row + (column * lda)];
            work[(row * width) + (n + column)] = (row == column) ? fb_zcon3_make(1.0, 0.0) : fb_zcon3_make(0.0, 0.0);
        }
    }

    for (int pivot_column = 0; pivot_column < n; ++pivot_column) {
        int pivot_row = pivot_column;
        double pivot_value = fb_zcon3_abs1(work[(pivot_row * width) + pivot_column]);

        for (int candidate = pivot_column + 1; candidate < n; ++candidate) {
            const double candidate_value = fb_zcon3_abs1(work[(candidate * width) + pivot_column]);

            if (candidate_value > pivot_value) {
                pivot_value = candidate_value;
                pivot_row = candidate;
            }
        }

        if (pivot_value <= DBL_MIN) {
            free(work);
            return 0.0;
        }

        if (pivot_row != pivot_column) {
            for (int column = 0; column < width; ++column) {
                const double _Complex temp = work[(pivot_row * width) + column];

                work[(pivot_row * width) + column] = work[(pivot_column * width) + column];
                work[(pivot_column * width) + column] = temp;
            }
        }

        const double _Complex pivot = work[(pivot_column * width) + pivot_column];
        for (int column = 0; column < width; ++column) {
            work[(pivot_column * width) + column] = fb_zcon3_divide(work[(pivot_column * width) + column], pivot);
        }

        for (int row = 0; row < n; ++row) {
            if (row == pivot_column) {
                continue;
            }

            const double _Complex factor = work[(row * width) + pivot_column];
            if (fb_zcon3_abs1(factor) == 0.0) {
                continue;
            }

            for (int column = 0; column < width; ++column) {
                work[(row * width) + column] -= fb_zcon3_multiply(factor, work[(pivot_column * width) + column]);
            }
        }
    }

    for (int row = 0; row < n; ++row) {
        double row_sum = 0.0;

        for (int column = 0; column < n; ++column) {
            row_sum += fb_zcon3_abs1(work[(row * width) + (n + column)]);
        }

        if (row_sum > inverse_norm) {
            inverse_norm = row_sum;
        }
    }

    free(work);
    return inverse_norm;
}

LAPACK_AUX FBR_EXPORT void zcon3_(int *n, double _Complex *a, int *lda, double *anorm, double *rcond, int *info) {
    if (rcond == NULL || info == NULL || n == NULL || lda == NULL || anorm == NULL) {
        return;
    }

    *info = 0;
    *rcond = 0.0;

    if (*n < 0) {
        *info = -1;
        return;
    }
    if (*n == 0) {
        *rcond = 1.0;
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
    if (*anorm <= 0.0) {
        return;
    }

    const double inverse_norm = fb_zcon3_inverse_infnorm(*n, a, *lda, info);
    if (*info != 0 || inverse_norm <= 0.0) {
        *rcond = 0.0;
        return;
    }

    *rcond = 1.0 / ((*anorm) * inverse_norm);
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }
}
