#include <blas_reference.h>

#include <stdlib.h>

static int fb_chegst_valid_itype(int itype) {
    return itype >= 1 && itype <= 3;
}

static int fb_chegst_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static void fb_chegst_zero_matrix(float _Complex *matrix, int lda, int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            matrix[row + (col * lda)] = 0.0F + (0.0F * _Complex_I);
        }
    }
}

static void fb_chegst_unpack_hermitian_upper(float _Complex *dst, int lda, const float _Complex *src, int ldsrc,
                                             int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            const float _Complex value = src[row + (col * ldsrc)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? (crealf(value) + (0.0F * _Complex_I)) : conjf(value);
        }
    }
}

static void fb_chegst_unpack_hermitian_lower(float _Complex *dst, int lda, const float _Complex *src, int ldsrc,
                                             int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            const float _Complex value = src[row + (col * ldsrc)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? (crealf(value) + (0.0F * _Complex_I)) : conjf(value);
        }
    }
}

static void fb_chegst_unpack_factor_upper(float _Complex *dst, int lda, const float _Complex *src, int ldsrc, int n) {
    int col;

    fb_chegst_zero_matrix(dst, lda, n);

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            dst[row + (col * lda)] = src[row + (col * ldsrc)];
        }
    }
}

static void fb_chegst_unpack_factor_lower(float _Complex *dst, int lda, const float _Complex *src, int ldsrc, int n) {
    int col;

    fb_chegst_zero_matrix(dst, lda, n);

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            dst[row + (col * lda)] = src[row + (col * ldsrc)];
        }
    }
}

static int fb_chegst_invert_upper(const float _Complex *factor, int lda, int n, float _Complex *inverse) {
    int col;

    fb_chegst_zero_matrix(inverse, lda, n);

    for (col = 0; col < n; col++) {
        int row;

        for (row = n - 1; row >= 0; row--) {
            float _Complex rhs = (row == col) ? (1.0F + (0.0F * _Complex_I)) : (0.0F + (0.0F * _Complex_I));
            int k;

            for (k = row + 1; k < n; k++) {
                rhs -= factor[row + (k * lda)] * inverse[k + (col * lda)];
            }

            if (cabsf(factor[row + (row * lda)]) == 0.0F) {
                return row + 1;
            }

            inverse[row + (col * lda)] = rhs / factor[row + (row * lda)];
        }
    }

    return 0;
}

static int fb_chegst_invert_lower(const float _Complex *factor, int lda, int n, float _Complex *inverse) {
    int col;

    fb_chegst_zero_matrix(inverse, lda, n);

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            float _Complex rhs = (row == col) ? (1.0F + (0.0F * _Complex_I)) : (0.0F + (0.0F * _Complex_I));
            int k;

            for (k = 0; k < row; k++) {
                rhs -= factor[row + (k * lda)] * inverse[k + (col * lda)];
            }

            if (cabsf(factor[row + (row * lda)]) == 0.0F) {
                return row + 1;
            }

            inverse[row + (col * lda)] = rhs / factor[row + (row * lda)];
        }
    }

    return 0;
}

static void fb_chegst_matmul(int n, const float _Complex *left, int lda_left, int left_conj_transpose,
                             const float _Complex *right, int lda_right, int right_conj_transpose, float _Complex *out,
                             int lda_out) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            float _Complex accum = 0.0F + (0.0F * _Complex_I);
            int k;

            for (k = 0; k < n; k++) {
                const float _Complex left_value =
                    left_conj_transpose ? conjf(left[k + (row * lda_left)]) : left[row + (k * lda_left)];
                const float _Complex right_value =
                    right_conj_transpose ? conjf(right[col + (k * lda_right)]) : right[k + (col * lda_right)];

                accum += left_value * right_value;
            }

            out[row + (col * lda_out)] = accum;
        }
    }
}

static void fb_chegst_store_hermitian_upper(float _Complex *dst, int lddst, const float _Complex *src, int lda, int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            const float _Complex value = src[row + (col * lda)];

            dst[row + (col * lddst)] = (row == col) ? (crealf(value) + (0.0F * _Complex_I)) : value;
            dst[col + (row * lddst)] = (row == col) ? (crealf(value) + (0.0F * _Complex_I)) : conjf(value);
        }
    }
}

static void fb_chegst_store_hermitian_lower(float _Complex *dst, int lddst, const float _Complex *src, int lda, int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            const float _Complex value = src[row + (col * lda)];

            dst[row + (col * lddst)] = (row == col) ? (crealf(value) + (0.0F * _Complex_I)) : value;
            dst[col + (row * lddst)] = (row == col) ? (crealf(value) + (0.0F * _Complex_I)) : conjf(value);
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void chegst_(int *itype, const char *uplo, int *n, float _Complex *a, int *lda,
                                      const float _Complex *b, int *ldb, int *info) {
    const int nn = (n != NULL) ? *n : 0;
    const int upper = (uplo != NULL) && (uplo[0] == 'U' || uplo[0] == 'u');
    const int full_lda = (nn > 1) ? nn : 1;
    float _Complex *full_a = NULL;
    float _Complex *full_factor = NULL;
    float _Complex *operand = NULL;
    float _Complex *temp = NULL;
    float _Complex *full_c = NULL;

    if (info == NULL) {
        return;
    }
    *info = 0;
    if (itype == NULL || uplo == NULL || n == NULL || a == NULL || lda == NULL || b == NULL || ldb == NULL) {
        return;
    }
    if (!fb_chegst_valid_itype(*itype)) {
        *info = -1;
        return;
    }
    if (!fb_chegst_valid_uplo(uplo[0])) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
        return;
    }
    if (*lda < ((nn > 0) ? nn : 1)) {
        *info = -5;
        return;
    }
    if (*ldb < ((nn > 0) ? nn : 1)) {
        *info = -7;
        return;
    }
    if (nn == 0) {
        return;
    }

    full_a = (float _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(float _Complex));
    full_factor = (float _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(float _Complex));
    operand = (float _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(float _Complex));
    temp = (float _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(float _Complex));
    full_c = (float _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(float _Complex));
    if (full_a == NULL || full_factor == NULL || operand == NULL || temp == NULL || full_c == NULL) {
        free(full_a);
        free(full_factor);
        free(operand);
        free(temp);
        free(full_c);
        *info = -100;
        return;
    }

    if (upper) {
        fb_chegst_unpack_hermitian_upper(full_a, full_lda, a, *lda, nn);
        fb_chegst_unpack_factor_upper(full_factor, full_lda, b, *ldb, nn);
    } else {
        fb_chegst_unpack_hermitian_lower(full_a, full_lda, a, *lda, nn);
        fb_chegst_unpack_factor_lower(full_factor, full_lda, b, *ldb, nn);
    }

    if (*itype == 1) {
        *info = upper ? fb_chegst_invert_upper(full_factor, full_lda, nn, operand)
                      : fb_chegst_invert_lower(full_factor, full_lda, nn, operand);
        if (*info == 0) {
            if (upper) {
                fb_chegst_matmul(nn, full_a, full_lda, 0, operand, full_lda, 0, temp, full_lda);
                fb_chegst_matmul(nn, operand, full_lda, 1, temp, full_lda, 0, full_c, full_lda);
            } else {
                fb_chegst_matmul(nn, full_a, full_lda, 0, operand, full_lda, 1, temp, full_lda);
                fb_chegst_matmul(nn, operand, full_lda, 0, temp, full_lda, 0, full_c, full_lda);
            }
        }
    } else if (*itype == 2) {
        if (upper) {
            fb_chegst_matmul(nn, full_a, full_lda, 0, full_factor, full_lda, 1, temp, full_lda);
            fb_chegst_matmul(nn, full_factor, full_lda, 0, temp, full_lda, 0, full_c, full_lda);
        } else {
            fb_chegst_matmul(nn, full_a, full_lda, 0, full_factor, full_lda, 0, temp, full_lda);
            fb_chegst_matmul(nn, full_factor, full_lda, 1, temp, full_lda, 0, full_c, full_lda);
        }
    } else {
        if (upper) {
            fb_chegst_matmul(nn, full_a, full_lda, 0, full_factor, full_lda, 0, temp, full_lda);
            fb_chegst_matmul(nn, full_factor, full_lda, 1, temp, full_lda, 0, full_c, full_lda);
        } else {
            fb_chegst_matmul(nn, full_a, full_lda, 0, full_factor, full_lda, 1, temp, full_lda);
            fb_chegst_matmul(nn, full_factor, full_lda, 0, temp, full_lda, 0, full_c, full_lda);
        }
    }

    if (*info == 0) {
        if (upper) {
            fb_chegst_store_hermitian_upper(a, *lda, full_c, full_lda, nn);
        } else {
            fb_chegst_store_hermitian_lower(a, *lda, full_c, full_lda, nn);
        }
    }

    free(full_a);
    free(full_factor);
    free(operand);
    free(temp);
    free(full_c);
}
