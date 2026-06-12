/* CGGTCON: Condition estimate for general tridiagonal matrix from GTTRF factors */
#include <blas_reference.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>

static float fb_cgtcon_abs(float _Complex value) {
    return cabsf(value);
}

static float fb_cgtcon_inverse_norm(const int n, const float _Complex *dl, const float _Complex *d,
                                    const float _Complex *du, const float _Complex *du2, const int *ipiv,
                                    float _Complex *workspace, const int want_infinity, int *info) {
    float ainv_norm = 0.0F;
    float *row_sums = NULL;
    const char trans = 'N';
    const int one = 1;
    const int ldb = n;

    *info = 0;

    if (want_infinity) {
        row_sums = (float *)malloc((size_t)n * sizeof(*row_sums));
        if (!row_sums) {
            return 0.0F;
        }
        for (int i = 0; i < n; ++i) {
            row_sums[i] = 0.0F;
        }
    }

    for (int column = 0; column < n; ++column) {
        float column_sum = 0.0F;

        for (int row = 0; row < n; ++row) {
            workspace[row] = 0.0F;
        }
        workspace[column] = 1.0F;

        cgttrs_(&trans, &n, &one, (float _Complex *)dl, (float _Complex *)d, (float _Complex *)du,
                (float _Complex *)du2, ipiv, workspace, &ldb, info);
        if (*info != 0) {
            if (row_sums) {
                free(row_sums);
            }
            return 0.0F;
        }

        for (int row = 0; row < n; ++row) {
            const float entry_abs = fb_cgtcon_abs(workspace[row]);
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

LAPACK_KERNEL FBR_EXPORT void cgtcon_(const char *norm, const int *n, const float _Complex *dl,
        const float _Complex *d, const float _Complex *du, const float _Complex *du2, const int *ipiv,
        const float *anorm, float *rcond, float _Complex *work, int *info) {
    float _Complex *workspace = work;
    float ainv_norm;
    int estimate_info = 0;
    int want_infinity;

    if (!info || !rcond) {
        return;
    }
    *info = 0;
    *rcond = 0.0F;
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
    if (*anorm < (float)0) {
        *info = -8;
        return;
    }
    if (*n == 0) {
        *rcond = 1.0F;
        return;
    }
    if (*anorm <= 0.0F) {
        return;
    }

    for (int i = 0; i < *n; ++i) {
        if (fb_cgtcon_abs(d[i]) <= FLT_MIN) {
            return;
        }
    }

    if (!workspace) {
        workspace = (float _Complex *)malloc((size_t)(*n) * sizeof(*workspace));
        if (!workspace) {
            return;
        }
    }

    want_infinity = (norm[0] == 'I');
    ainv_norm = fb_cgtcon_inverse_norm(*n, dl, d, du, du2, ipiv, workspace, want_infinity, &estimate_info);

    if (!work) {
        free(workspace);
    }

    if (estimate_info != 0) {
        *info = estimate_info;
        return;
    }
    if (ainv_norm <= 0.0F) {
        return;
    }

    *rcond = 1.0F / (*anorm * ainv_norm);
    if (*rcond > 1.0F) {
        *rcond = 1.0F;
    }
}

