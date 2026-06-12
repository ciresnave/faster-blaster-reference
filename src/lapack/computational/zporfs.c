/**
 * @file zporfs.c
 * @brief Reference implementation of ZPORFS (complex double positive definite iterative refinement)
 */
#include <blas_reference.h>

extern void zpotrs_(const char *uplo, const int *n, const int *nrhs,
                    const double _Complex *a, const int *lda, double _Complex *b,
                    const int *ldb, int *info);

static double zporfs_abs(double _Complex value) {
    const double re = __real__(value);
    const double im = __imag__(value);
    return sqrt((re * re) + (im * im));
}

static double _Complex zporfs_entry(const double _Complex *a, int lda, int upper, int row, int col) {
    if (upper) {
        return (row <= col) ? a[row + (col * lda)] : conj(a[col + (row * lda)]);
    }

    return (row >= col) ? a[row + (col * lda)] : conj(a[col + (row * lda)]);
}

LAPACK_KERNEL FBR_EXPORT void zporfs_(char *uplo, int *n, int *nrhs,
    double _Complex *a, int *lda, double _Complex *af, int *ldaf,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info)
{
    int correction_info;
    int ldb_work;
    int nn;
    int nrhss;
    int upper;
    int one;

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

    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0; berr[j] = 0.0; }
    if (nn == 0 || nrhss == 0) {
        return;
    }

    (void)rwork;
    for (int rhs = 0; rhs < nrhss; rhs++) {
        double _Complex *b_rhs = b + ((ptrdiff_t)rhs * (*ldb));
        double _Complex *x_rhs = x + ((ptrdiff_t)rhs * (*ldx));
        double berr_val = 0.0;
        double correction_norm = 0.0;
        double solution_norm = 0.0;

        for (int row = 0; row < nn; row++) {
            double _Complex ax = 0.0 + (0.0 * _Complex_I);
            double denom = zporfs_abs(b_rhs[row]);

            for (int col = 0; col < nn; col++) {
                const double _Complex entry = zporfs_entry(a, *lda, upper, row, col);

                ax += entry * x_rhs[col];
                denom += zporfs_abs(entry) * zporfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0) {
                const double ratio = zporfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (zporfs_abs(work[row]) > 0.0) {
                berr_val = 1.0;
            }
        }

        correction_info = 0;
        zpotrs_(uplo, &nn, &one, af, ldaf, work, &ldb_work, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; row++) {
            const double correction_abs = zporfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (zporfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = zporfs_abs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}

