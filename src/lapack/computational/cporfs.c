/**
 * @file cporfs.c
 * @brief Reference implementation of CPORFS (complex float positive definite iterative refinement)
 */
#include <blas_reference.h>

extern void cpotrs_(const char *uplo, const int *n, const int *nrhs,
                    const float _Complex *a, const int *lda, float _Complex *b,
                    const int *ldb, int *info);

static float cporfs_abs(float _Complex value) {
    const float re = __real__(value);
    const float im = __imag__(value);
    return sqrtf((re * re) + (im * im));
}

static float _Complex cporfs_entry(const float _Complex *a, int lda, int upper, int row, int col) {
    if (upper) {
        return (row <= col) ? a[row + (col * lda)] : conjf(a[col + (row * lda)]);
    }

    return (row >= col) ? a[row + (col * lda)] : conjf(a[col + (row * lda)]);
}

LAPACK_KERNEL FBR_EXPORT void cporfs_(char *uplo, int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *af, int *ldaf,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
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

    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0f; berr[j] = 0.0f; }
    if (nn == 0 || nrhss == 0) {
        return;
    }

    (void)rwork;
    for (int rhs = 0; rhs < nrhss; rhs++) {
        float _Complex *b_rhs = b + ((ptrdiff_t)rhs * (*ldb));
        float _Complex *x_rhs = x + ((ptrdiff_t)rhs * (*ldx));
        float berr_val = 0.0f;
        float correction_norm = 0.0f;
        float solution_norm = 0.0f;

        for (int row = 0; row < nn; row++) {
            float _Complex ax = 0.0f + (0.0f * _Complex_I);
            float denom = cporfs_abs(b_rhs[row]);

            for (int col = 0; col < nn; col++) {
                const float _Complex entry = cporfs_entry(a, *lda, upper, row, col);

                ax += entry * x_rhs[col];
                denom += cporfs_abs(entry) * cporfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0f) {
                const float ratio = cporfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (cporfs_abs(work[row]) > 0.0f) {
                berr_val = 1.0f;
            }
        }

        correction_info = 0;
        cpotrs_(uplo, &nn, &one, af, ldaf, work, &ldb_work, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; row++) {
            const float correction_abs = cporfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (cporfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = cporfs_abs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0f) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}

