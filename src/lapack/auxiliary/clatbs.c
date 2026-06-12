#include <stdint.h>

#include <blas_reference.h>

#include <stdlib.h>

extern void xerbla_(char *srname, int *info);
extern void clatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *a, int *lda,
                    float _Complex *x, float *scale, float *cnorm, int *info);

static int clatbs_lsame(char lhs, char rhs) {
    if (lhs >= 'a' && lhs <= 'z') {
        lhs = (char)(lhs - ('a' - 'A'));
    }
    if (rhs >= 'a' && rhs <= 'z') {
        rhs = (char)(rhs - ('a' - 'A'));
    }
    return lhs == rhs;
}

LAPACK_AUX FBR_EXPORT void clatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd,
                                   float _Complex *ab, int *ldab, float _Complex *x, float *scale, float *cnorm,
                                   int *info) {
    int n_val;
    int kd_val;
    int ldab_val;
    int upper;
    float _Complex *dense;
    int dense_lda;

    if (!uplo || !trans || !diag || !normin || !n || !kd || !ab || !ldab || !x || !scale || !cnorm || !info) {
        return;
    }

    n_val = *n;
    kd_val = *kd;
    ldab_val = *ldab;
    upper = clatbs_lsame(*uplo, 'U');

    *info = 0;
    *scale = 1.0F;

    if (!upper && !clatbs_lsame(*uplo, 'L')) {
        *info = -1;
    } else if (!clatbs_lsame(*trans, 'N') && !clatbs_lsame(*trans, 'T') && !clatbs_lsame(*trans, 'C')) {
        *info = -2;
    } else if (!clatbs_lsame(*diag, 'N') && !clatbs_lsame(*diag, 'U')) {
        *info = -3;
    } else if (!clatbs_lsame(*normin, 'N') && !clatbs_lsame(*normin, 'Y')) {
        *info = -4;
    } else if (n_val < 0) {
        *info = -5;
    } else if (kd_val < 0) {
        *info = -6;
    } else if (ldab_val < kd_val + 1) {
        *info = -8;
    }

    if (*info != 0) {
        int parameter = -*info;

        xerbla_("CLATBS", &parameter);
        return;
    }

    if (n_val == 0) {
        return;
    }

    dense = (float _Complex *)calloc((size_t)n_val * (size_t)n_val, sizeof(*dense));
    if (!dense) {
        *scale = 0.0F;
        return;
    }

    dense_lda = n_val;
    for (int col = 0; col < n_val; ++col) {
        if (upper) {
            int row_start = (col > kd_val) ? (col - kd_val) : 0;

            for (int row = row_start; row <= col; ++row) {
                dense[row + (col * dense_lda)] = ab[(kd_val + row - col) + (col * ldab_val)];
            }
        } else {
            int row_end = (col + kd_val < n_val) ? (col + kd_val) : (n_val - 1);

            for (int row = col; row <= row_end; ++row) {
                dense[row + (col * dense_lda)] = ab[(row - col) + (col * ldab_val)];
            }
        }
    }

    clatrs_(uplo, trans, diag, normin, n, dense, &dense_lda, x, scale, cnorm, info);
    free(dense);
}
