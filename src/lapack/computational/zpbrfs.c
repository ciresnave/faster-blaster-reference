/**
 * @file zpbrfs.c
 * @brief Reference implementation of ZPBRFS (complex double PD banded iterative refinement)
 */
#include <blas_reference.h>

extern void zpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs,
                    const double _Complex *ab, const int *ldab, double _Complex *b,
                    const int *ldb, int *info);

static double zpbrfs_abs(double _Complex value) {
    const double re = __real__(value);
    const double im = __imag__(value);
    return sqrt((re * re) + (im * im));
}

static double _Complex zpbrfs_entry(const double _Complex *ab, int ldab, int n, int kd, int upper, int row, int col) {
    if (row < 0 || row >= n || col < 0 || col >= n) {
        return 0.0 + (0.0 * _Complex_I);
    }
    if (upper) {
        if (row <= col) {
            if (col - row > kd) {
                return 0.0 + (0.0 * _Complex_I);
            }
            return ab[(kd + row - col) + (col * ldab)];
        }
        if (row - col > kd) {
            return 0.0 + (0.0 * _Complex_I);
        }
        return conj(ab[(kd + col - row) + (row * ldab)]);
    }
    if (row >= col) {
        if (row - col > kd) {
            return 0.0 + (0.0 * _Complex_I);
        }
        return ab[(row - col) + (col * ldab)];
    }
    if (col - row > kd) {
        return 0.0 + (0.0 * _Complex_I);
    }
    return conj(ab[(col - row) + (row * ldab)]);
}

LAPACK_KERNEL FBR_EXPORT void zpbrfs_(char *uplo, int *n, int *kd, int *nrhs,
    double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info)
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

    (void)rwork;
    for (int rhs = 0; rhs < nrhss; rhs++) {
        double _Complex *b_rhs = b + ((ptrdiff_t)rhs * (*ldb));
        double _Complex *x_rhs = x + ((ptrdiff_t)rhs * (*ldx));
        double berr_val = 0.0;
        double correction_norm = 0.0;
        double solution_norm = 0.0;

        for (int row = 0; row < nn; row++) {
            const int col_begin = (row > band) ? (row - band) : 0;
            const int col_end = (row + band < nn - 1) ? (row + band) : (nn - 1);
            double _Complex ax = 0.0 + (0.0 * _Complex_I);
            double denom = zpbrfs_abs(b_rhs[row]);

            for (int col = col_begin; col <= col_end; col++) {
                const double _Complex entry = zpbrfs_entry(ab, *ldab, nn, band, upper, row, col);

                ax += entry * x_rhs[col];
                denom += zpbrfs_abs(entry) * zpbrfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0) {
                const double ratio = zpbrfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (zpbrfs_abs(work[row]) > 0.0) {
                berr_val = 1.0;
            }
        }

        correction_info = 0;
        zpbtrs_(uplo, &nn, &band, &one, afb, ldafb, work, &ldb_work, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; row++) {
            const double correction_abs = zpbrfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (zpbrfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = zpbrfs_abs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}

