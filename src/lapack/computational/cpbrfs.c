/**
 * @file cpbrfs.c
 * @brief Reference implementation of CPBRFS (complex float PD banded iterative refinement)
 */
#include <blas_reference.h>

extern void cpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs,
                    const float _Complex *ab, const int *ldab, float _Complex *b,
                    const int *ldb, int *info);

static float cpbrfs_abs(float _Complex value) {
    const float re = __real__(value);
    const float im = __imag__(value);
    return sqrtf((re * re) + (im * im));
}

static float _Complex cpbrfs_entry(const float _Complex *ab, int ldab, int n, int kd, int upper, int row, int col) {
    if (row < 0 || row >= n || col < 0 || col >= n) {
        return 0.0F + (0.0F * _Complex_I);
    }
    if (upper) {
        if (row <= col) {
            if (col - row > kd) {
                return 0.0F + (0.0F * _Complex_I);
            }
            return ab[(kd + row - col) + (col * ldab)];
        }
        if (row - col > kd) {
            return 0.0F + (0.0F * _Complex_I);
        }
        return conjf(ab[(kd + col - row) + (row * ldab)]);
    }
    if (row >= col) {
        if (row - col > kd) {
            return 0.0F + (0.0F * _Complex_I);
        }
        return ab[(row - col) + (col * ldab)];
    }
    if (col - row > kd) {
        return 0.0F + (0.0F * _Complex_I);
    }
    return conjf(ab[(col - row) + (row * ldab)]);
}

LAPACK_KERNEL FBR_EXPORT void cpbrfs_(char *uplo, int *n, int *kd, int *nrhs,
    float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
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
        ferr[j] = 0.0f;
        berr[j] = 0.0f;
    }

    (void)rwork;
    for (int rhs = 0; rhs < nrhss; rhs++) {
        float _Complex *b_rhs = b + ((ptrdiff_t)rhs * (*ldb));
        float _Complex *x_rhs = x + ((ptrdiff_t)rhs * (*ldx));
        float berr_val = 0.0f;
        float correction_norm = 0.0f;
        float solution_norm = 0.0f;

        for (int row = 0; row < nn; row++) {
            const int col_begin = (row > band) ? (row - band) : 0;
            const int col_end = (row + band < nn - 1) ? (row + band) : (nn - 1);
            float _Complex ax = 0.0f + (0.0f * _Complex_I);
            float denom = cpbrfs_abs(b_rhs[row]);

            for (int col = col_begin; col <= col_end; col++) {
                const float _Complex entry = cpbrfs_entry(ab, *ldab, nn, band, upper, row, col);

                ax += entry * x_rhs[col];
                denom += cpbrfs_abs(entry) * cpbrfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0f) {
                const float ratio = cpbrfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (cpbrfs_abs(work[row]) > 0.0f) {
                berr_val = 1.0f;
            }
        }

        correction_info = 0;
        cpbtrs_(uplo, &nn, &band, &one, afb, ldafb, work, &ldb_work, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; row++) {
            const float correction_abs = cpbrfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (cpbrfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = cpbrfs_abs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0f) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}

