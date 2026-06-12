/**
 * @file dpbrfs.c
 * @brief Reference implementation of DPBRFS (real double PD banded iterative refinement)
 */
#include <blas_reference.h>

extern void dpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs,
                    const double *ab, const int *ldab, double *b, const int *ldb,
                    int *info);

static double dpbrfs_entry(const double *ab, int ldab, int n, int kd, int upper, int row, int col) {
    if (row < 0 || row >= n || col < 0 || col >= n) {
        return 0.0;
    }
    if (upper) {
        if (row <= col) {
            if (col - row > kd) {
                return 0.0;
            }
            return ab[(kd + row - col) + (col * ldab)];
        }
        if (row - col > kd) {
            return 0.0;
        }
        return ab[(kd + col - row) + (row * ldab)];
    }
    if (row >= col) {
        if (row - col > kd) {
            return 0.0;
        }
        return ab[(row - col) + (col * ldab)];
    }
    if (col - row > kd) {
        return 0.0;
    }
    return ab[(col - row) + (row * ldab)];
}

LAPACK_KERNEL FBR_EXPORT void dpbrfs_(char *uplo, int *n, int *kd, int *nrhs,
    double *ab, int *ldab, double *afb, int *ldafb,
    double *b, int *ldb, double *x, int *ldx,
    double *ferr, double *berr, double *work, int *iwork, int *info)
{
    int correction_info;
    int ldb_work;
    int nn;
    int band;
    int nrhss;
    int upper;
    int one;

    if (!uplo || !n || !kd || !nrhs || !ldab || !ldafb || !ldb || !ldx || !info) {
        return;
    }

    *info = 0;
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*kd < 0) {
        *info = -3;
        return;
    }
    if (*nrhs < 0) {
        *info = -4;
        return;
    }
    if (*ldab < *kd + 1) {
        *info = -6;
        return;
    }
    if (*ldafb < *kd + 1) {
        *info = -8;
        return;
    }
    if (*ldb < ((*n > 0) ? *n : 1)) {
        *info = -10;
        return;
    }
    if (*ldx < ((*n > 0) ? *n : 1)) {
        *info = -12;
        return;
    }
    if (*n == 0 || *nrhs == 0) {
        return;
    }

    nn = *n;
    band = *kd;
    nrhss = *nrhs;
    upper = (*uplo == 'U' || *uplo == 'u');
    one = 1;
    ldb_work = nn;

    for (int j = 0; j < nrhss; j++) {
        ferr[j] = 0.0;
        berr[j] = 0.0;
    }

    (void)iwork;
    for (int rhs = 0; rhs < nrhss; rhs++) {
        double *b_rhs = b + ((ptrdiff_t)rhs * (*ldb));
        double *x_rhs = x + ((ptrdiff_t)rhs * (*ldx));
        double berr_val = 0.0;
        double correction_norm = 0.0;
        double solution_norm = 0.0;

        for (int row = 0; row < nn; row++) {
            const int col_begin = (row > band) ? (row - band) : 0;
            const int col_end = (row + band < nn - 1) ? (row + band) : (nn - 1);
            double ax = 0.0;
            double denom = fabs(b_rhs[row]);

            for (int col = col_begin; col <= col_end; col++) {
                const double entry = dpbrfs_entry(ab, *ldab, nn, band, upper, row, col);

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
        dpbtrs_(uplo, &nn, &band, &one, afb, ldafb, work, &ldb_work, &correction_info);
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

