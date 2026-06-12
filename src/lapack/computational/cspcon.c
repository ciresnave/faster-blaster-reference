/**
 * @file cspcon.c
 * @brief Reference implementation of CSPCON (complex float symmetric packed condition estimate)
 */
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

extern void csptrs_(char *uplo, int *n, int *nrhs,
    float _Complex *ap, int *ipiv,
    float _Complex *b, int *ldb, int *info);

static float fb_cspcon_inverse_one_norm(char *uplo, int n, float _Complex *ap, int *ipiv, float _Complex *workspace,
                                        int *info) {
    float ainv_norm = 0.0F;
    int one = 1;
    int ldb = n;

    *info = 0;

    for (int column = 0; column < n; ++column) {
        float column_sum = 0.0F;

        for (int row = 0; row < n; ++row) {
            workspace[row] = 0.0F;
        }
        workspace[column] = 1.0F;

        csptrs_(uplo, &n, &one, ap, ipiv, workspace, &ldb, info);
        if (*info != 0) {
            return 0.0F;
        }

        for (int row = 0; row < n; ++row) {
            column_sum += cabsf(workspace[row]);
        }
        if (column_sum > ainv_norm) {
            ainv_norm = column_sum;
        }
    }

    return ainv_norm;
}

LAPACK_KERNEL FBR_EXPORT void cspcon_(char *uplo, int *n, float _Complex *ap, int *ipiv,
    float *anorm, float *rcond, float _Complex *work, int *info)
{
    float _Complex *workspace = work;
    float ainv_norm;
    int estimate_info = 0;

    if (!uplo || !n || !anorm || !rcond || !info) {
        return;
    }

    *info = 0;
    *rcond = 0.0F;
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }

    int nn = *n;
    if (nn < 0) { *info = -2; return; }
    if (*anorm < 0.0f) {
        *info = -5;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0F;
        return;
    }
    if (*anorm == 0.0F) {
        return;
    }

    if (!workspace) {
        workspace = (float _Complex *)malloc((size_t)nn * sizeof(*workspace));
        if (!workspace) {
            return;
        }
    }

    ainv_norm = fb_cspcon_inverse_one_norm(uplo, nn, ap, ipiv, workspace, &estimate_info);

    if (!work) {
        free(workspace);
    }

    if (estimate_info != 0) {
        *info = estimate_info;
        return;
    }
    if (ainv_norm == 0.0F) {
        return;
    }

    *rcond = 1.0F / ((*anorm) * ainv_norm);
    if (*rcond > 1.0F) {
        *rcond = 1.0F;
    }
}

