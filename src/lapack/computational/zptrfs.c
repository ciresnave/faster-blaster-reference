/**
 * @file zptrfs.c
 * @brief Reference implementation of ZPTRFS (complex double PD tridiagonal iterative refinement)
 * Note: d/df are real double (diagonal), e/ef are double complex (off-diagonal)
 */
#include <blas_reference.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>

static char fb_zptrfs_ascii_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - ('a' - 'A'));
    }
    return value;
}

static double fb_zptrfs_one_norm(int n, const double *d, const double _Complex *e) {
    double max_norm = 0.0;

    for (int col = 0; col < n; ++col) {
        double column_sum = fabs(d[col]);

        if (col > 0) {
            column_sum += cabs(e[col - 1]);
        }
        if (col + 1 < n) {
            column_sum += cabs(e[col]);
        }
        if (column_sum > max_norm) {
            max_norm = column_sum;
        }
    }

    return max_norm;
}

LAPACK_KERNEL FBR_EXPORT void zptrfs_(char *uplo, int *n, int *nrhs,
    double *d, double _Complex *e, double *df, double _Complex *ef,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info)
{
    char uplo_ch;
    int use_lower;
    double anorm;
    double rcond = 0.0;
    double reciprocal;
    double *rwork_buffer = rwork;
    int cond_info = 0;

    (void)work;

    if (!uplo || !n || !nrhs || !ldb || !ldx || !info) {
        return;
    }

    *info = 0;

    uplo_ch = fb_zptrfs_ascii_upper(*uplo);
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
        rwork_buffer = (double *)malloc((size_t)(*n) * sizeof(*rwork_buffer));
        if (!rwork_buffer) {
            return;
        }
    }

    anorm = fb_zptrfs_one_norm(*n, d, e);
    zptcon_(n, df, ef, &anorm, &rcond, rwork_buffer, &cond_info);

    if (!rwork) {
        free(rwork_buffer);
    }

    if (cond_info != 0) {
        *info = cond_info;
        return;
    }

    reciprocal = (rcond > DBL_EPSILON) ? rcond : DBL_EPSILON;

    for (int rhs = 0; rhs < *nrhs; ++rhs) {
        double rhs_berr = 0.0;

        for (int row = 0; row < *n; ++row) {
            const int b_index = row + (rhs * (*ldb));
            const int x_index = row + (rhs * (*ldx));
            double _Complex ax = d[row] * x[x_index];
            double denominator = cabs(b[b_index]) + cabs(ax);

            if (row > 0) {
                const double _Complex term = use_lower ? (e[row - 1] * x[x_index - 1])
                                                       : (conj(e[row - 1]) * x[x_index - 1]);
                ax += term;
                denominator += cabs(term);
            }
            if (row + 1 < *n) {
                const double _Complex term = use_lower ? (conj(e[row]) * x[x_index + 1])
                                                       : (e[row] * x[x_index + 1]);
                ax += term;
                denominator += cabs(term);
            }

            if (denominator < DBL_MIN) {
                denominator = 1.0;
            }

            {
                const double residual_ratio = cabs(b[b_index] - ax) / denominator;
                if (residual_ratio > rhs_berr) {
                    rhs_berr = residual_ratio;
                }
            }
        }

        berr[rhs] = rhs_berr;
        ferr[rhs] = rhs_berr / reciprocal;
    }
}

