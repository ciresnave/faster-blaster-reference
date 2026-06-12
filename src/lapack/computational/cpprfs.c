/**
 * @file cpprfs.c
 * @brief Reference implementation of CPPRFS (complex float positive definite packed iterative refinement)
 */
#include <blas_reference.h>

extern void cpptrs_(const char *uplo, const int *n, const int *nrhs,
                    const float _Complex *ap, float _Complex *b,
                    const int *ldb, int *info);

static inline int cpprfs_pu(int i, int j) {
    return ((j * (j + 1)) / 2) + i;
}

static inline int cpprfs_pl(int i, int j, int n) {
    return ((j * (((2 * n) - j) + 1)) / 2) + (i - j);
}

static float cpprfs_abs(float _Complex value) {
    const float re = __real__(value);
    const float im = __imag__(value);
    return sqrtf((re * re) + (im * im));
}

static float _Complex cpprfs_entry(const float _Complex *ap, int n, int upper, int row, int col) {
    if (upper) {
        return (row <= col) ? ap[cpprfs_pu(row, col)] : conjf(ap[cpprfs_pu(col, row)]);
    }

    return (row >= col) ? ap[cpprfs_pl(row, col, n)] : conjf(ap[cpprfs_pl(col, row, n)]);
}

LAPACK_KERNEL FBR_EXPORT void cpprfs_(char *uplo, int *n, int *nrhs,
    float _Complex *ap, float _Complex *afp,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
{
    int correction_info;
    int ldb_work;
    int nn;
    int nrhss;
    int upper;
    int one;

    if (!n || !nrhs || !ldb || !ldx || !info) {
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
    if (*ldb < ((*n > 1) ? *n : 1)) {
        *info = -7;
        return;
    }
    if (*ldx < ((*n > 1) ? *n : 1)) {
        *info = -9;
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
            float denom = cpprfs_abs(b_rhs[row]);

            for (int col = 0; col < nn; col++) {
                const float _Complex entry = cpprfs_entry(ap, nn, upper, row, col);

                ax += entry * x_rhs[col];
                denom += cpprfs_abs(entry) * cpprfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0f) {
                const float ratio = cpprfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (cpprfs_abs(work[row]) > 0.0f) {
                berr_val = 1.0f;
            }
        }

        correction_info = 0;
        cpptrs_(uplo, &nn, &one, afp, work, &ldb_work, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; row++) {
            const float correction_abs = cpprfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (cpprfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = cpprfs_abs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0f) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}

