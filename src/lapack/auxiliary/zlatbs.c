#include <stdint.h>

#include <blas_reference.h>

#include <stdlib.h>

extern void xerbla_(char *srname, int *info);
extern void zlatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *a, int *lda,
                    double _Complex *x, double *scale, double *cnorm, int *info);

static int zlatbs_lsame(char lhs, char rhs) {
    if (lhs >= 'a' && lhs <= 'z') {
        lhs = (char)(lhs - ('a' - 'A'));
    }
    if (rhs >= 'a' && rhs <= 'z') {
        rhs = (char)(rhs - ('a' - 'A'));
    }
    return lhs == rhs;
}

LAPACK_AUX FBR_EXPORT void zlatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd,
                                   double _Complex *ab, int *ldab, double _Complex *x, double *scale, double *cnorm,
                                   int *info) {
    int n_val;
    int kd_val;
    int ldab_val;
    int upper;
    double _Complex *dense;
    int dense_lda;

    if (!uplo || !trans || !diag || !normin || !n || !kd || !ab || !ldab || !x || !scale || !cnorm || !info) {
        return;
    }

    n_val = *n;
    kd_val = *kd;
    ldab_val = *ldab;
    upper = zlatbs_lsame(*uplo, 'U');

    *info = 0;
    *scale = 1.0;

    if (!upper && !zlatbs_lsame(*uplo, 'L')) {
        *info = -1;
    } else if (!zlatbs_lsame(*trans, 'N') && !zlatbs_lsame(*trans, 'T') && !zlatbs_lsame(*trans, 'C')) {
        *info = -2;
    } else if (!zlatbs_lsame(*diag, 'N') && !zlatbs_lsame(*diag, 'U')) {
        *info = -3;
    } else if (!zlatbs_lsame(*normin, 'N') && !zlatbs_lsame(*normin, 'Y')) {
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

        xerbla_("ZLATBS", &parameter);
        return;
    }

    if (n_val == 0) {
        return;
    }

    dense = (double _Complex *)calloc((size_t)n_val * (size_t)n_val, sizeof(*dense));
    if (!dense) {
        *scale = 0.0;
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

    zlatrs_(uplo, trans, diag, normin, n, dense, &dense_lda, x, scale, cnorm, info);
    free(dense);
}
