/**
 * @file cptrfs.c
 * @brief Reference implementation of CPTRFS (complex float PD tridiagonal iterative refinement)
 * Note: d/df are real (diagonal), e/ef are complex (off-diagonal)
 */
#include <blas_reference.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>

static char fb_cptrfs_ascii_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - ('a' - 'A'));
    }
    return value;
}

static float fb_cptrfs_one_norm(int n, const float *d, const float _Complex *e) {
    float max_norm = 0.0F;

    for (int col = 0; col < n; ++col) {
        float column_sum = fabsf(d[col]);

        if (col > 0) {
            column_sum += cabsf(e[col - 1]);
        }
        if (col + 1 < n) {
            column_sum += cabsf(e[col]);
        }
        if (column_sum > max_norm) {
            max_norm = column_sum;
        }
    }

    return max_norm;
}

LAPACK_KERNEL FBR_EXPORT void cptrfs_(char *uplo, int *n, int *nrhs,
    float *d, float _Complex *e, float *df, float _Complex *ef,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
{
    char uplo_ch;
    int use_lower;
    float anorm;
    float rcond = 0.0F;
    float reciprocal;
    float *rwork_buffer = rwork;
    int cond_info = 0;

    (void)work;

    if (!uplo || !n || !nrhs || !ldb || !ldx || !info) {
        return;
    }

    *info = 0;

    uplo_ch = fb_cptrfs_ascii_upper(*uplo);
    use_lower = (uplo_ch == 'L');

    if (uplo_ch != 'L' && uplo_ch != 'U') {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*nrhs < 0) {
        *info = -3;
        return;
    }
    if (*ldb < ((*n > 1) ? *n : 1)) {
        *info = -9;
        return;
    }
    if (*ldx < ((*n > 1) ? *n : 1)) {
        *info = -11;
        return;
    }
    if (*n == 0 || *nrhs == 0) {
        return;
    }
    if (!d || !df || !b || !x || !ferr || !berr || (*n > 1 && (!e || !ef))) {
        return;
    }

    if (!rwork_buffer) {
        rwork_buffer = (float *)malloc((size_t)(*n) * sizeof(*rwork_buffer));
        if (!rwork_buffer) {
            return;
        }
    }

    anorm = fb_cptrfs_one_norm(*n, d, e);
    cptcon_(n, df, ef, &anorm, &rcond, rwork_buffer, &cond_info);

    if (!rwork) {
        free(rwork_buffer);
    }

    if (cond_info != 0) {
        *info = cond_info;
        return;
    }

    reciprocal = (rcond > FLT_EPSILON) ? rcond : FLT_EPSILON;

    for (int rhs = 0; rhs < *nrhs; ++rhs) {
        float rhs_berr = 0.0F;

        for (int row = 0; row < *n; ++row) {
            const int b_index = row + (rhs * (*ldb));
            const int x_index = row + (rhs * (*ldx));
            float _Complex ax = d[row] * x[x_index];
            float denominator = cabsf(b[b_index]) + cabsf(ax);

            if (row > 0) {
                const float _Complex term = use_lower ? (e[row - 1] * x[x_index - 1])
                                                      : (conjf(e[row - 1]) * x[x_index - 1]);
                ax += term;
                denominator += cabsf(term);
            }
            if (row + 1 < *n) {
                const float _Complex term = use_lower ? (conjf(e[row]) * x[x_index + 1])
                                                      : (e[row] * x[x_index + 1]);
                ax += term;
                denominator += cabsf(term);
            }

            if (denominator < FLT_MIN) {
                denominator = 1.0F;
            }

            {
                const float residual_ratio = cabsf(b[b_index] - ax) / denominator;
                if (residual_ratio > rhs_berr) {
                    rhs_berr = residual_ratio;
                }
            }
        }

        berr[rhs] = rhs_berr;
        ferr[rhs] = rhs_berr / reciprocal;
    }
}

