#include "../../../include/complex_math_builtins.h"
#include <stdint.h>

#include <blas_reference.h>

#include <stdlib.h>

extern void xerbla_(char *srname, int *info);
extern void clatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *a, int *lda,
                    float _Complex *x, float *scale, float *cnorm, int *info);

static int clatps_lsame(char lhs, char rhs) {
    if (lhs >= 'a' && lhs <= 'z') {
        lhs = (char)(lhs - ('a' - 'A'));
    }
    if (rhs >= 'a' && rhs <= 'z') {
        rhs = (char)(rhs - ('a' - 'A'));
    }
    return lhs == rhs;
}

LAPACK_AUX FBR_EXPORT void clatps_(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *ap,
                                   float _Complex *x, float *scale, float *cnorm, int *info) {
    int n_val;
    int upper;
    float _Complex *dense;
    int dense_lda;
    int packed_index;

    if (!uplo || !trans || !diag || !normin || !n || !ap || !x || !scale || !cnorm || !info) {
        return;
    }

    n_val = *n;
    upper = clatps_lsame(*uplo, 'U');

    *info = 0;
    *scale = 1.0F;

    if (!upper && !clatps_lsame(*uplo, 'L')) {
        *info = -1;
    } else if (!clatps_lsame(*trans, 'N') && !clatps_lsame(*trans, 'T') && !clatps_lsame(*trans, 'C')) {
        *info = -2;
    } else if (!clatps_lsame(*diag, 'N') && !clatps_lsame(*diag, 'U')) {
        *info = -3;
    } else if (!clatps_lsame(*normin, 'N') && !clatps_lsame(*normin, 'Y')) {
        *info = -4;
    } else if (n_val < 0) {
        *info = -5;
    }

    if (*info != 0) {
        int parameter = -*info;

        xerbla_("CLATPS", &parameter);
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

    clatrs_(uplo, trans, diag, normin, n, dense, &dense_lda, x, scale, cnorm, info);
    free(dense);
}
