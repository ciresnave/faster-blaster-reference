#include "../../../include/complex_math_builtins.h"
#include <stdint.h>

#include <blas_reference.h>

#include <stdlib.h>

extern void xerbla_(char *srname, int *info);
extern void zlatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *a, int *lda,
                    double _Complex *x, double *scale, double *cnorm, int *info);

static int zlatps_lsame(char lhs, char rhs) {
    if (lhs >= 'a' && lhs <= 'z') {
        lhs = (char)(lhs - ('a' - 'A'));
    }
    if (rhs >= 'a' && rhs <= 'z') {
        rhs = (char)(rhs - ('a' - 'A'));
    }
    return lhs == rhs;
}

LAPACK_AUX FBR_EXPORT void zlatps_(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *ap,
                                   double _Complex *x, double *scale, double *cnorm, int *info) {
    int n_val;
    int upper;
    double _Complex *dense;
    int dense_lda;
    int packed_index;

    if (!uplo || !trans || !diag || !normin || !n || !ap || !x || !scale || !cnorm || !info) {
        return;
    }

    n_val = *n;
    upper = zlatps_lsame(*uplo, 'U');

    *info = 0;
    *scale = 1.0;

    if (!upper && !zlatps_lsame(*uplo, 'L')) {
        *info = -1;
    } else if (!zlatps_lsame(*trans, 'N') && !zlatps_lsame(*trans, 'T') && !zlatps_lsame(*trans, 'C')) {
        *info = -2;
    } else if (!zlatps_lsame(*diag, 'N') && !zlatps_lsame(*diag, 'U')) {
        *info = -3;
    } else if (!zlatps_lsame(*normin, 'N') && !zlatps_lsame(*normin, 'Y')) {
        *info = -4;
    } else if (n_val < 0) {
        *info = -5;
    }

    if (*info != 0) {
        int parameter = -*info;

        xerbla_("ZLATPS", &parameter);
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
    packed_index = 0;

    if (upper) {
        for (int col = 0; col < n_val; ++col) {
            for (int row = 0; row <= col; ++row) {
                dense[row + (col * dense_lda)] = ap[packed_index++];
            }
        }
    } else {
        for (int col = 0; col < n_val; ++col) {
            for (int row = col; row < n_val; ++row) {
                dense[row + (col * dense_lda)] = ap[packed_index++];
            }
        }
    }

    zlatrs_(uplo, trans, diag, normin, n, dense, &dense_lda, x, scale, cnorm, info);
    free(dense);
}
