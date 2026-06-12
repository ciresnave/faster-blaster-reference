/**
 * @file ssprfs.c
 * @brief Reference implementation of SSPRFS (real float symmetric packed iterative refinement)
 */
#include <blas_reference.h>

extern void ssptrs_(char *uplo, int *n, int *nrhs, float *ap,
                    int *ipiv, float *b, int *ldb, int *info);

static inline int ssprfs_pu(int i, int j) {
    return ((j * (j + 1)) / 2) + i;
}

static inline int ssprfs_pl(int i, int j, int n) {
    return ((j * (((2 * n) - j) + 1)) / 2) + (i - j);
}

static float ssprfs_entry(const float *ap, int n, int upper, int row, int col) {
    if (upper) {
        if (row > col) {
            const int temp = row;
            row = col;
            col = temp;
        }
        return ap[ssprfs_pu(row, col)];
    }

    if (row < col) {
        const int temp = row;
        row = col;
        col = temp;
    }
    return ap[ssprfs_pl(row, col, n)];
}

LAPACK_KERNEL FBR_EXPORT void ssprfs_(char *uplo, int *n, int *nrhs,
    float *ap, float *afp, int *ipiv,
    float *b, int *ldb, float *x, int *ldx,
    float *ferr, float *berr, float *work, int *iwork, int *info)
{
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
        ferr[j] = 0.0f;
        berr[j] = 0.0f;
    }
    if (nn == 0 || nrhss == 0) {
        return;
    }

    (void)iwork;
    for (int rhs = 0; rhs < nrhss; rhs++) {
        float *b_rhs = b + ((ptrdiff_t)rhs * ldb_val);
        float *x_rhs = x + ((ptrdiff_t)rhs * ldx_val);
        float berr_val = 0.0f;
        float correction_norm = 0.0f;
        float solution_norm = 0.0f;

        for (int row = 0; row < nn; row++) {
            float ax = 0.0f;
            float denom = fabsf(b_rhs[row]);

            for (int col = 0; col < nn; col++) {
                const float entry = ssprfs_entry(ap, nn, upper, row, col);

                ax += entry * x_rhs[col];
                denom += fabsf(entry) * fabsf(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0f) {
                const float ratio = fabsf(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (fabsf(work[row]) > 0.0f) {
                berr_val = 1.0f;
            }
        }

        correction_info = 0;
        ssptrs_(uplo, n, &one, afp, ipiv, work, &ldb_work, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; row++) {
            const float correction_abs = fabsf(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (fabsf(x_rhs[row]) > solution_norm) {
                solution_norm = fabsf(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0f) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}

