/**
 * @file csprfs.c
 * @brief Reference implementation of CSPRFS (complex float symmetric packed iterative refinement)
 */
#include <blas_reference.h>

extern void csptrs_(char *uplo, int *n, int *nrhs, float _Complex *ap,
                    int *ipiv, float _Complex *b, int *ldb, int *info);

static inline int csprfs_pu(int i, int j) {
    return ((j * (j + 1)) / 2) + i;
}

static inline int csprfs_pl(int i, int j, int n) {
    return ((j * (((2 * n) - j) + 1)) / 2) + (i - j);
}

static float csprfs_abs(float _Complex value) {
    const float re = __real__(value);
    const float im = __imag__(value);
    return sqrtf((re * re) + (im * im));
}

static float _Complex csprfs_entry(const float _Complex *ap, int n, int upper, int row, int col) {
    if (upper) {
        if (row > col) {
            const int temp = row;
            row = col;
            col = temp;
        }
        return ap[csprfs_pu(row, col)];
    }

    if (row < col) {
        const int temp = row;
        row = col;
        col = temp;
    }
    return ap[csprfs_pl(row, col, n)];
}

LAPACK_KERNEL FBR_EXPORT void csprfs_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv,
                                      float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr,
                                      float *berr, float _Complex *work, float *rwork, int *info) {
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
        ferr[j] = 0.0F;
        berr[j] = 0.0F;
    }
    if (nn == 0 || nrhss == 0) {
        return;
    }

    (void)rwork;
    for (int rhs = 0; rhs < nrhss; rhs++) {
        float _Complex *b_rhs = b + ((ptrdiff_t)rhs * ldb_val);
        float _Complex *x_rhs = x + ((ptrdiff_t)rhs * ldx_val);
        float berr_val = 0.0F;
        float correction_norm = 0.0F;
        float solution_norm = 0.0F;

        for (int row = 0; row < nn; row++) {
            float _Complex ax = 0.0F + (0.0F * _Complex_I);
            float denom = csprfs_abs(b_rhs[row]);

            for (int col = 0; col < nn; col++) {
                const float _Complex entry = csprfs_entry(ap, nn, upper, row, col);

                ax += entry * x_rhs[col];
                denom += csprfs_abs(entry) * csprfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0F) {
                const float ratio = csprfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (csprfs_abs(work[row]) > 0.0F) {
                berr_val = 1.0F;
            }
        }

        correction_info = 0;
        csptrs_(uplo, n, &one, afp, ipiv, work, &ldb_work, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; row++) {
            const float correction_abs = csprfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (csprfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = csprfs_abs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0F) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}
