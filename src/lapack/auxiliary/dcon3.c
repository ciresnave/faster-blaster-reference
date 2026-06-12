/**
 * @file dcon3.c
 * @brief DCON3 - Estimate reciprocal of the infinity-norm condition number
 */

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include <blas_reference.h>

static double fb_dcon3_inverse_infnorm(int n, const double *a, int lda, int *info) {
    const int width = 2 * n;
    double *work = (double *)malloc((size_t)n * (size_t)width * sizeof(double));
    double inverse_norm = 0.0;

    if (work == NULL) {
        *info = -6;
        return 0.0;
    }

    for (int row = 0; row < n; ++row) {
        for (int column = 0; column < n; ++column) {
            work[(row * width) + column] = a[row + (column * lda)];
            work[(row * width) + (n + column)] = (row == column) ? 1.0 : 0.0;
        }
    }

    for (int pivot_column = 0; pivot_column < n; ++pivot_column) {
        int pivot_row = pivot_column;
        double pivot_value = fabs(work[(pivot_row * width) + pivot_column]);

        for (int candidate = pivot_column + 1; candidate < n; ++candidate) {
            const double candidate_value = fabs(work[(candidate * width) + pivot_column]);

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
                const double temp = work[(pivot_row * width) + column];

                work[(pivot_row * width) + column] = work[(pivot_column * width) + column];
                work[(pivot_column * width) + column] = temp;
            }
        }

        const double pivot = work[(pivot_column * width) + pivot_column];
        for (int column = 0; column < width; ++column) {
            work[(pivot_column * width) + column] /= pivot;
        }

        for (int row = 0; row < n; ++row) {
            if (row == pivot_column) {
                continue;
            }

            const double factor = work[(row * width) + pivot_column];
            if (factor == 0.0) {
                continue;
            }

            for (int column = 0; column < width; ++column) {
                work[(row * width) + column] -= factor * work[(pivot_column * width) + column];
            }
        }
    }

    for (int row = 0; row < n; ++row) {
        double row_sum = 0.0;

        for (int column = 0; column < n; ++column) {
            row_sum += fabs(work[(row * width) + (n + column)]);
        }

        if (row_sum > inverse_norm) {
            inverse_norm = row_sum;
        }
    }

    free(work);
    return inverse_norm;
}

LAPACK_AUX FBR_EXPORT void dcon3_(int *n, double *a, int *lda, double *anorm, double *rcond, int *info) {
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

    const double inverse_norm = fb_dcon3_inverse_infnorm(*n, a, *lda, info);
    if (*info != 0 || inverse_norm <= 0.0) {
        *rcond = 0.0;
        return;
    }

    *rcond = 1.0 / ((*anorm) * inverse_norm);
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }
}
