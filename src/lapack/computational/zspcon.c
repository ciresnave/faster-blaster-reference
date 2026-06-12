/**
 * @file zspcon.c
 * @brief Reference implementation of ZSPCON (complex double symmetric packed condition estimate)
 */
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

extern void zsptrs_(char *uplo, int *n, int *nrhs,
    double _Complex *ap, int *ipiv,
    double _Complex *b, int *ldb, int *info);

static double fb_zspcon_inverse_one_norm(char *uplo, int n, double _Complex *ap, int *ipiv,
                                         double _Complex *workspace, int *info) {
    double ainv_norm = 0.0;
    int one = 1;
    int ldb = n;

    *info = 0;

    for (int column = 0; column < n; ++column) {
        double column_sum = 0.0;

        for (int row = 0; row < n; ++row) {
            workspace[row] = 0.0;
        }
        workspace[column] = 1.0;

        zsptrs_(uplo, &n, &one, ap, ipiv, workspace, &ldb, info);
        if (*info != 0) {
            return 0.0;
        }

        for (int row = 0; row < n; ++row) {
            column_sum += cabs(workspace[row]);
        }
        if (column_sum > ainv_norm) {
            ainv_norm = column_sum;
        }
    }

    return ainv_norm;
}

LAPACK_KERNEL FBR_EXPORT void zspcon_(char *uplo, int *n, double _Complex *ap, int *ipiv,
    double *anorm, double *rcond, double _Complex *work, int *info)
{
    double _Complex *workspace = work;
    double ainv_norm;
    int estimate_info = 0;

    if (!uplo || !n || !anorm || !rcond || !info) {
        return;
    }

    *info = 0;
    *rcond = 0.0;
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }

    int nn = *n;
    if (nn < 0) { *info = -2; return; }
    if (*anorm < 0.0) {
        *info = -5;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0;
        return;
    }
    if (*anorm == 0.0) {
        return;
    }

    if (!workspace) {
        workspace = (double _Complex *)malloc((size_t)nn * sizeof(*workspace));
        if (!workspace) {
            return;
        }
    }

    ainv_norm = fb_zspcon_inverse_one_norm(uplo, nn, ap, ipiv, workspace, &estimate_info);

    if (!work) {
        free(workspace);
    }

    if (estimate_info != 0) {
        *info = estimate_info;
        return;
    }
    if (ainv_norm == 0.0) {
        return;
    }

    *rcond = 1.0 / ((*anorm) * ainv_norm);
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }
}

