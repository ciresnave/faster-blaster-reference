/* ztrfs - Provide error bounds for complex double triangular systems. */
#include <fbr_export.h>

#include "../../../include/blas_attributes.h"
#include "../../../include/complex_math_builtins.h"

extern void ztrtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double _Complex *a,
                    int *lda, double _Complex *b, int *ldb, int *info);

static double ztrfs_cabs(double _Complex value) {
    return sqrt((__real__(value) * __real__(value)) + (__imag__(value) * __imag__(value)));
}

static double _Complex ztrfs_get_op_a(char uplo, char trans, char diag, const double _Complex *a, int lda, int row,
                                      int col) {
    int unit_diag = (diag == 'U' || diag == 'u');
    if (trans == 'N' || trans == 'n') {
        if ((uplo == 'U' || uplo == 'u') && row > col) {
            return 0.0;
        }
        if ((uplo == 'L' || uplo == 'l') && row < col) {
            return 0.0;
        }
        if (row == col && unit_diag) {
            return 1.0;
        }
        return a[row + (col * lda)];
    }

    if ((uplo == 'U' || uplo == 'u') && col > row) {
        return 0.0;
    }
    if ((uplo == 'L' || uplo == 'l') && col < row) {
        return 0.0;
    }
    if (row == col && unit_diag) {
        return 1.0;
    }
    if (trans == 'C' || trans == 'c') {
        return conj(a[col + (row * lda)]);
    }
    return a[col + (row * lda)];
}

LAPACK_KERNEL FBR_EXPORT void ztrfs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, double _Complex *a,
                                     int *lda, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr,
                                     double *berr, double _Complex *work, double *rwork, int *info) {
    if (!uplo || !trans || !diag || !n || !nrhs || !lda || !ldb || !ldx || !ferr || !berr || !info) {
        return;
    }

    int n_val = *n;
    int nrhs_val = *nrhs;
    int lda_val = *lda;
    int ldb_val = *ldb;
    int ldx_val = *ldx;

    *info = 0;
    (void)rwork;
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }
    if (*trans != 'N' && *trans != 'n' && *trans != 'T' && *trans != 't' && *trans != 'C' && *trans != 'c') {
        *info = -2;
        return;
    }
    if (*diag != 'N' && *diag != 'n' && *diag != 'U' && *diag != 'u') {
        *info = -3;
        return;
    }
    if (n_val < 0) {
        *info = -4;
        return;
    }
    if (nrhs_val < 0) {
        *info = -5;
        return;
    }
    if (lda_val < (n_val > 0 ? n_val : 1)) {
        *info = -7;
        return;
    }
    if (ldb_val < (n_val > 0 ? n_val : 1)) {
        *info = -9;
        return;
    }
    if (ldx_val < (n_val > 0 ? n_val : 1)) {
        *info = -11;
        return;
    }

    if (n_val == 0 || nrhs_val == 0) {
        for (int j = 0; j < nrhs_val; ++j) {
            ferr[j] = 0.0;
            berr[j] = 0.0;
        }
        return;
    }

    for (int j = 0; j < nrhs_val; ++j) {
        for (int i = 0; i < n_val; ++i) {
            work[i] = b[i + (j * ldb_val)];
        }

        double max_berr = 0.0;
        for (int row = 0; row < n_val; ++row) {
            double denom = ztrfs_cabs(b[row + (j * ldb_val)]);
            for (int col = 0; col < n_val; ++col) {
                double _Complex op_a = ztrfs_get_op_a(*uplo, *trans, *diag, a, lda_val, row, col);
                work[row] -= op_a * x[col + (j * ldx_val)];
                denom += ztrfs_cabs(op_a) * ztrfs_cabs(x[col + (j * ldx_val)]);
            }

            double ratio = (denom > 0.0) ? ztrfs_cabs(work[row]) / denom : ztrfs_cabs(work[row]);
            if (ratio > max_berr) {
                max_berr = ratio;
            }
        }
        berr[j] = max_berr;

        int one = 1;
        int solve_info = 0;
        int work_ld = n_val;
        ztrtrs_(uplo, trans, diag, &n_val, &one, a, &lda_val, work, &work_ld, &solve_info);
        (void)solve_info;

        double dnorm = 0.0;
        double xnorm = 0.0;
        for (int i = 0; i < n_val; ++i) {
            double delta = ztrfs_cabs(work[i]);
            double xval = ztrfs_cabs(x[i + (j * ldx_val)]);
            if (delta > dnorm) {
                dnorm = delta;
            }
            if (xval > xnorm) {
                xnorm = xval;
            }
        }
        ferr[j] = (xnorm > 0.0) ? dnorm / xnorm : dnorm;
    }
}
