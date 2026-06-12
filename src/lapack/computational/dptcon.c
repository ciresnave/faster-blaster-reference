/* DPTCON: Condition of positive definite tridiagonal matrix from PTTRF factors */
#include <blas_reference.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>

static double fb_dptcon_inverse_one_norm(int n, const double *d, const double *e, double *scratch) {
    double max_column_sum = 0.0;

    for (int column = 0; column < n; ++column) {
        double column_sum = 0.0;

        for (int row = 0; row < n; ++row) {
            scratch[row] = 0.0;
        }
        scratch[column] = 1.0;

        for (int row = 1; row < n; ++row) {
            scratch[row] -= e[row - 1] * scratch[row - 1];
        }
        for (int row = 0; row < n; ++row) {
            scratch[row] /= d[row];
        }
        for (int row = n - 2; row >= 0; --row) {
            scratch[row] -= e[row] * scratch[row + 1];
        }

        for (int row = 0; row < n; ++row) {
            column_sum += fabs(scratch[row]);
        }
        if (column_sum > max_column_sum) {
            max_column_sum = column_sum;
        }
    }

    return max_column_sum;
}

LAPACK_KERNEL FBR_EXPORT void dptcon_(const int *n, const double *d, const double *e,
        const double *anorm, double *rcond, double *work, int *info) {
    if (!n) {
        if (info) *info = 0;
        return;
    }

    int nn = *n;
    double ainv_norm;
    double *scratch = work;

    if (!info || !rcond || !anorm) {
        return;
    }

    *info = 0;
    *rcond = (double)0;
    if (nn < 0) { *info = -1; return; }
    if (nn == 0) { *rcond = (double)1; return; }
    if (*anorm == (double)0) return;
    if (!d || (nn > 1 && !e))
        return;

    for (int i = 0; i < nn; i++) {
        if (d[i] <= (double)0)
            return;
    }

    if (!scratch) {
        scratch = (double *)malloc((size_t)nn * sizeof(*scratch));
        if (!scratch) {
            return;
        }
    }

    ainv_norm = fb_dptcon_inverse_one_norm(nn, d, e, scratch);

    if (!work) {
        free(scratch);
    }

    if (ainv_norm > 0.0) {
        double estimate = 1.0 / ((*anorm) * ainv_norm);

        *rcond = (estimate > 1.0) ? 1.0 : estimate;
    }
}

