/**
 * @file zsprfs.c
 * @brief Reference implementation of ZSPRFS (complex double symmetric packed iterative refinement)
 */
#include <blas_reference.h>

extern void zsptrs_(char *uplo, int *n, int *nrhs, double _Complex *ap,
                    int *ipiv, double _Complex *b, int *ldb, int *info);

static inline int zsprfs_pu(int i, int j) {
    return ((j * (j + 1)) / 2) + i;
}

static inline int zsprfs_pl(int i, int j, int n) {
    return ((j * (((2 * n) - j) + 1)) / 2) + (i - j);
}

static double zsprfs_abs(double _Complex value) {
    const double re = __real__(value);
    const double im = __imag__(value);
    return sqrt((re * re) + (im * im));
}

static double _Complex zsprfs_entry(const double _Complex *ap, int n, int upper, int row, int col) {
    if (upper) {
        if (row > col) {
            const int temp = row;
            row = col;
            col = temp;
        }
        return ap[zsprfs_pu(row, col)];
    }

    if (row < col) {
        const int temp = row;
        row = col;
        col = temp;
    }
    return ap[zsprfs_pl(row, col, n)];
}

LAPACK_KERNEL FBR_EXPORT void zsprfs_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp,
                                      int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx,
                                      double *ferr, double *berr, double _Complex *work, double *rwork, int *info) {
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

    (void)rwork;
    for (int rhs = 0; rhs < nrhss; rhs++) {
        double _Complex *b_rhs = b + ((ptrdiff_t)rhs * ldb_val);
        double _Complex *x_rhs = x + ((ptrdiff_t)rhs * ldx_val);
        double berr_val = 0.0;
        double correction_norm = 0.0;
        double solution_norm = 0.0;

        for (int row = 0; row < nn; row++) {
            double _Complex ax = 0.0 + (0.0 * _Complex_I);
            double denom = zsprfs_abs(b_rhs[row]);

            for (int col = 0; col < nn; col++) {
                const double _Complex entry = zsprfs_entry(ap, nn, upper, row, col);

                ax += entry * x_rhs[col];
                denom += zsprfs_abs(entry) * zsprfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0) {
                const double ratio = zsprfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (zsprfs_abs(work[row]) > 0.0) {
                berr_val = 1.0;
            }
        }

        correction_info = 0;
        zsptrs_(uplo, n, &one, afp, ipiv, work, &ldb_work, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; row++) {
            const double correction_abs = zsprfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (zsprfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = zsprfs_abs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}
