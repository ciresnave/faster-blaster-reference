/* SPTCON: Condition of positive definite tridiagonal matrix from PTTRF factors */
#include <blas_reference.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>

static float fb_sptcon_inverse_one_norm(int n, const float *d, const float *e, float *scratch) {
    float max_column_sum = 0.0F;

    for (int column = 0; column < n; ++column) {
        float column_sum = 0.0F;

        for (int row = 0; row < n; ++row) {
            scratch[row] = 0.0F;
        }
        scratch[column] = 1.0F;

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
            column_sum += fabsf(scratch[row]);
        }
        if (column_sum > max_column_sum) {
            max_column_sum = column_sum;
        }
    }

    return max_column_sum;
}

LAPACK_KERNEL FBR_EXPORT void sptcon_(const int *n, const float *d, const float *e,
        const float *anorm, float *rcond, float *work, int *info) {
    if (!n) {
        if (info) *info = 0;
        return;
    }

    int nn = *n;
    float ainv_norm;
    float *scratch = work;

    if (!info || !rcond || !anorm) {
        return;
    }

    *info = 0;
    *rcond = (float)0;
    if (nn < 0) { *info = -1; return; }
    if (nn == 0) { *rcond = (float)1; return; }
    if (*anorm == (float)0) return;
    if (!d || (nn > 1 && !e))
        return;

    for (int i = 0; i < nn; i++) {
        if (d[i] <= (float)0)
            return;
    }

    if (!scratch) {
        scratch = (float *)malloc((size_t)nn * sizeof(*scratch));
        if (!scratch) {
            return;
        }
    }

    ainv_norm = fb_sptcon_inverse_one_norm(nn, d, e, scratch);

    if (!work) {
        free(scratch);
    }

    if (ainv_norm > 0.0F) {
        float estimate = 1.0F / ((*anorm) * ainv_norm);

        *rcond = (estimate > 1.0F) ? 1.0F : estimate;
    }
}

