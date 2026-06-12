#include <blas_reference.h>

extern void dsptrs_(char *uplo, int *n, int *nrhs, double *ap,
                    int *ipiv, double *b, int *ldb, int *info);

static inline int dsprfs_pu(int i, int j) {
    return ((j * (j + 1)) / 2) + i;
}

static inline int dsprfs_pl(int i, int j, int n) {
    return ((j * (((2 * n) - j) + 1)) / 2) + (i - j);
}

static double dsprfs_entry(const double *ap, int n, int upper, int row, int col) {
    if (upper) {
        if (row > col) {
            const int temp = row;
            row = col;
            col = temp;
        }
        return ap[dsprfs_pu(row, col)];
    }

    if (row < col) {
        const int temp = row;
        row = col;
        col = temp;
    }
    return ap[dsprfs_pl(row, col, n)];
}

LAPACK_KERNEL FBR_EXPORT void dsprfs_(const char *uplo, const int *n, const int *nrhs, const double *ap,
                                      const double *afp, const int *ipiv, const double *b, const int *ldb, double *x,
                                      const int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info) {
    int correction_info;
    int ldb_work;
    int nn;
    int nrhss;
    int ldb_val;
    int ldx_val;
    int one;
    int upper;

    if (!info) {
        return;
    }

    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (!n || *n < 0) {
        *info = -2;
        return;
    }
    if (!nrhs || *nrhs < 0) {
        *info = -3;
        return;
    }

    nn = *n;
    nrhss = *nrhs;
    ldb_val = (ldb != NULL) ? *ldb : 0;
    ldx_val = (ldx != NULL) ? *ldx : 0;
    if (!ldb || ldb_val < ((nn > 0) ? nn : 1)) {
        *info = -8;
        return;
    }
    if (!ldx || ldx_val < ((nn > 0) ? nn : 1)) {
        *info = -10;
        return;
    }

    one = 1;
    ldb_work = nn;
    upper = (*uplo == 'U' || *uplo == 'u');

    for (int j = 0; j < nrhss; j++) {
        ferr[j] = 0.0;
        berr[j] = 0.0;
    }
    if (nn == 0 || nrhss == 0) {
        return;
    }

    (void)iwork;
    for (int rhs = 0; rhs < nrhss; rhs++) {
        const double *b_rhs = b + ((ptrdiff_t)rhs * ldb_val);
        double *x_rhs = x + ((ptrdiff_t)rhs * ldx_val);
        double berr_val = 0.0;
        double correction_norm = 0.0;
        double solution_norm = 0.0;

        for (int row = 0; row < nn; row++) {
            double ax = 0.0;
            double denom = fabs(b_rhs[row]);

            for (int col = 0; col < nn; col++) {
                const double entry = dsprfs_entry(ap, nn, upper, row, col);

                ax += entry * x_rhs[col];
                denom += fabs(entry) * fabs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0) {
                const double ratio = fabs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (fabs(work[row]) > 0.0) {
                berr_val = 1.0;
            }
        }

        correction_info = 0;
        dsptrs_((char *)uplo, (int *)n, &one, (double *)afp, (int *)ipiv, work, &ldb_work, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; row++) {
            const double correction_abs = fabs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (fabs(x_rhs[row]) > solution_norm) {
                solution_norm = fabs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}
