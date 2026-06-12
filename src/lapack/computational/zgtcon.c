/* ZGGTCON: Condition estimate for general tridiagonal matrix from GTTRF factors */
#include <blas_reference.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>

static double fb_zgtcon_abs(double _Complex value) {
    return cabs(value);
}

static double fb_zgtcon_inverse_norm(const int n, const double _Complex *dl, const double _Complex *d,
                                     const double _Complex *du, const double _Complex *du2, const int *ipiv,
                                     double _Complex *workspace, const int want_infinity, int *info) {
    double ainv_norm = 0.0;
    double *row_sums = NULL;
    const char trans = 'N';
    const int one = 1;
    const int ldb = n;

    *info = 0;

    if (want_infinity) {
        row_sums = (double *)malloc((size_t)n * sizeof(*row_sums));
        if (!row_sums) {
            return 0.0;
        }
        for (int i = 0; i < n; ++i) {
            row_sums[i] = 0.0;
        }
    }

    for (int column = 0; column < n; ++column) {
        double column_sum = 0.0;

        for (int row = 0; row < n; ++row) {
            workspace[row] = 0.0;
        }
        workspace[column] = 1.0;

        zgttrs_(&trans, &n, &one, (double _Complex *)dl, (double _Complex *)d, (double _Complex *)du,
                (double _Complex *)du2, ipiv, workspace, &ldb, info);
        if (*info != 0) {
            if (row_sums) {
                free(row_sums);
            }
            return 0.0;
        }

        for (int row = 0; row < n; ++row) {
            const double entry_abs = fb_zgtcon_abs(workspace[row]);
            column_sum += entry_abs;
            if (want_infinity) {
                row_sums[row] += entry_abs;
            }
        }

        if (!want_infinity && column_sum > ainv_norm) {
            ainv_norm = column_sum;
        }
    }

    if (want_infinity) {
        for (int row = 0; row < n; ++row) {
            if (row_sums[row] > ainv_norm) {
                ainv_norm = row_sums[row];
            }
        }
        free(row_sums);
    }

    return ainv_norm;
}

LAPACK_KERNEL FBR_EXPORT void zgtcon_(const char *norm, const int *n, const double _Complex *dl,
        const double _Complex *d, const double _Complex *du, const double _Complex *du2, const int *ipiv,
        const double *anorm, double *rcond, double _Complex *work, int *info) {
    double _Complex *workspace = work;
    double ainv_norm;
    int estimate_info = 0;
    int want_infinity;

    if (!info || !rcond) {
        return;
    }
    *info = 0;
    *rcond = 0.0;
    if (!n || !norm || !anorm) {
        return;
    }

    if (*n < 0) {
        *info = -2;
        return;
    }
    if (norm[0] != 'O' && norm[0] != '1' && norm[0] != 'I') {
        *info = -1;
        return;
    }
    if (*anorm < (double)0) {
        *info = -8;
        return;
    }
    if (*n == 0) {
        *rcond = 1.0;
        return;
    }
    if (*anorm <= 0.0) {
        return;
    }

    for (int i = 0; i < *n; ++i) {
        if (fb_zgtcon_abs(d[i]) <= DBL_MIN) {
            return;
        }
    }

    if (!workspace) {
        workspace = (double _Complex *)malloc((size_t)(*n) * sizeof(*workspace));
        if (!workspace) {
            return;
        }
    }

    want_infinity = (norm[0] == 'I');
    ainv_norm = fb_zgtcon_inverse_norm(*n, dl, d, du, du2, ipiv, workspace, want_infinity, &estimate_info);

    if (!work) {
        free(workspace);
    }

    if (estimate_info != 0) {
        *info = estimate_info;
        return;
    }
    if (ainv_norm <= 0.0) {
        return;
    }

    *rcond = 1.0 / (*anorm * ainv_norm);
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }
}

