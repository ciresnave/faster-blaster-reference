/**
 * @file dporfs.c
 * @brief Reference implementation of DPORFS (real double positive-definite iterative refinement)
 */
#include <blas_reference.h>

extern void dpotrs_(const char *uplo, const int *n, const int *nrhs, const double *a,
                    const int *lda, double *b, const int *ldb, int *info);

static double dporfs_entry(const double *a, int lda, int n, int upper, int row, int col) {
    if (row < 0 || row >= n || col < 0 || col >= n) {
        return 0.0;
    }
    if (upper) {
        return (row <= col) ? a[row + (col * lda)] : a[col + (row * lda)];
    }
    return (row >= col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

LAPACK_KERNEL FBR_EXPORT void dporfs_(char *uplo, int *n, int *nrhs,
    double *a, int *lda, double *af, int *ldaf,
    double *b, int *ldb, double *x, int *ldx,
    double *ferr, double *berr, double *work, int *iwork, int *info)
{
    int correction_info;
    int ldb_work;
    int nn;
    int nrhss;
    int one;
    int upper;

    if (!n || !nrhs || !lda || !ldaf || !ldb || !ldx || !info) {
        if (info) {
            *info = 0;
        }
        return;
    }

    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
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
    if (*lda < ((*n > 1) ? *n : 1)) {
        *info = -5;
        return;
    }
    if (*ldaf < ((*n > 1) ? *n : 1)) {
        *info = -7;
        return;
    }
    if (*ldb < ((*n > 1) ? *n : 1)) {
        *info = -10;
        return;
    }
    if (*ldx < ((*n > 1) ? *n : 1)) {
        *info = -12;
        return;
    }

    nn = *n;
    nrhss = *nrhs;
    upper = (*uplo == 'U' || *uplo == 'u');
    one = 1;
    ldb_work = nn;

    for (int j = 0; j < nrhss; j++) {
        ferr[j] = 0.0;
        berr[j] = 0.0;
    }
    if (nn == 0 || nrhss == 0) {
        return;
    }

    (void)iwork;
    for (int rhs = 0; rhs < nrhss; rhs++) {
        double *b_rhs = b + ((ptrdiff_t)rhs * (*ldb));
        double *x_rhs = x + ((ptrdiff_t)rhs * (*ldx));
        double berr_val = 0.0;
        double correction_norm = 0.0;
        double solution_norm = 0.0;

        for (int row = 0; row < nn; row++) {
            double ax = 0.0;
            double denom = fabs(b_rhs[row]);

            for (int col = 0; col < nn; col++) {
                const double entry = dporfs_entry(a, *lda, nn, upper, row, col);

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
        dpotrs_(uplo, &nn, &one, af, ldaf, work, &ldb_work, &correction_info);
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

