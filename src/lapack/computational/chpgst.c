#include <blas_reference.h>

#include <stdlib.h>

static int fb_chpgst_valid_itype(int itype) {
    return itype >= 1 && itype <= 3;
}

static int fb_chpgst_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static void fb_chpgst_zero_matrix(float _Complex *matrix, int lda, int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            matrix[row + (col * lda)] = 0.0F + (0.0F * _Complex_I);
        }
    }
}

static void fb_chpgst_unpack_hermitian_upper(float _Complex *dst, int lda, const float _Complex *ap, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            const float _Complex value = ap[index++];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? (crealf(value) + (0.0F * _Complex_I)) : conjf(value);
        }
    }
}

static void fb_chpgst_unpack_hermitian_lower(float _Complex *dst, int lda, const float _Complex *ap, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            const float _Complex value = ap[index++];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? (crealf(value) + (0.0F * _Complex_I)) : conjf(value);
        }
    }
}

static void fb_chpgst_unpack_factor_upper(float _Complex *dst, int lda, const float _Complex *bp, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            dst[row + (col * lda)] = bp[index++];
        }
    }
}

static void fb_chpgst_unpack_factor_lower(float _Complex *dst, int lda, const float _Complex *bp, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            dst[row + (col * lda)] = bp[index++];
        }
    }
}

static int fb_chpgst_invert_upper(const float _Complex *factor, int lda, int n, float _Complex *inverse) {
    int col;

    fb_chpgst_zero_matrix(inverse, lda, n);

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

static int fb_chpgst_invert_lower(const float _Complex *factor, int lda, int n, float _Complex *inverse) {
    int col;

    fb_chpgst_zero_matrix(inverse, lda, n);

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

static void fb_chpgst_matmul(int n, const float _Complex *left, int lda_left, int left_conj_transpose,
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

static void fb_chpgst_pack_hermitian_upper(float _Complex *ap, const float _Complex *src, int lda, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            const float _Complex value = src[row + (col * lda)];

            ap[index++] = (row == col) ? (crealf(value) + (0.0F * _Complex_I)) : value;
        }
    }
}

static void fb_chpgst_pack_hermitian_lower(float _Complex *ap, const float _Complex *src, int lda, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            const float _Complex value = src[row + (col * lda)];

            ap[index++] = (row == col) ? (crealf(value) + (0.0F * _Complex_I)) : value;
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void chpgst_(int *itype, char *uplo, int *n, float _Complex *ap, float _Complex *bp,
                                      int *info) {
    const int nn = *n;
    const int upper = (*uplo == 'U' || *uplo == 'u');
    const int full_lda = (nn > 1) ? nn : 1;
    float _Complex *full_a = NULL;
    float _Complex *full_factor = NULL;
    float _Complex *operand = NULL;
    float _Complex *temp = NULL;
    float _Complex *full_c = NULL;

    *info = 0;

    if (!fb_chpgst_valid_itype(*itype)) {
        *info = -1;
        return;
    }
    if (!fb_chpgst_valid_uplo(*uplo)) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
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
        fb_chpgst_unpack_hermitian_upper(full_a, full_lda, ap, nn);
        fb_chpgst_unpack_factor_upper(full_factor, full_lda, bp, nn);
    } else {
        fb_chpgst_unpack_hermitian_lower(full_a, full_lda, ap, nn);
        fb_chpgst_unpack_factor_lower(full_factor, full_lda, bp, nn);
    }

    if (*itype == 1) {
        *info = upper ? fb_chpgst_invert_upper(full_factor, full_lda, nn, operand)
                      : fb_chpgst_invert_lower(full_factor, full_lda, nn, operand);
        if (*info == 0) {
            if (upper) {
                fb_chpgst_matmul(nn, full_a, full_lda, 0, operand, full_lda, 0, temp, full_lda);
                fb_chpgst_matmul(nn, operand, full_lda, 1, temp, full_lda, 0, full_c, full_lda);
            } else {
                fb_chpgst_matmul(nn, full_a, full_lda, 0, operand, full_lda, 1, temp, full_lda);
                fb_chpgst_matmul(nn, operand, full_lda, 0, temp, full_lda, 0, full_c, full_lda);
            }
        }
    } else {
        if (upper) {
            fb_chpgst_matmul(nn, full_a, full_lda, 0, full_factor, full_lda, 1, temp, full_lda);
            fb_chpgst_matmul(nn, full_factor, full_lda, 0, temp, full_lda, 0, full_c, full_lda);
        } else {
            fb_chpgst_matmul(nn, full_a, full_lda, 0, full_factor, full_lda, 0, temp, full_lda);
            fb_chpgst_matmul(nn, full_factor, full_lda, 1, temp, full_lda, 0, full_c, full_lda);
        }
    }

    if (*info == 0) {
        if (upper) {
            fb_chpgst_pack_hermitian_upper(ap, full_c, full_lda, nn);
        } else {
            fb_chpgst_pack_hermitian_lower(ap, full_c, full_lda, nn);
        }
    }

    free(full_a);
    free(full_factor);
    free(operand);
    free(temp);
    free(full_c);
}
