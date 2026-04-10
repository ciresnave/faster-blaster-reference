#include <blas_reference.h>

#include <stdlib.h>

static int fb_sspgst_valid_itype(int itype) {
    return itype >= 1 && itype <= 3;
}

static int fb_sspgst_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static void fb_sspgst_zero_matrix(float *matrix, int lda, int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            matrix[row + (col * lda)] = 0.0F;
        }
    }
}

static void fb_sspgst_unpack_symmetric_upper(float *dst, int lda, const float *ap, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            const float value = ap[index++];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = value;
        }
    }
}

static void fb_sspgst_unpack_symmetric_lower(float *dst, int lda, const float *ap, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            const float value = ap[index++];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = value;
        }
    }
}

static void fb_sspgst_unpack_factor_upper(float *dst, int lda, const float *bp, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            dst[row + (col * lda)] = bp[index++];
        }
    }
}

static void fb_sspgst_unpack_factor_lower(float *dst, int lda, const float *bp, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            dst[row + (col * lda)] = bp[index++];
        }
    }
}

static int fb_sspgst_invert_upper(const float *factor, int lda, int n, float *inverse) {
    int col;

    fb_sspgst_zero_matrix(inverse, lda, n);

    for (col = 0; col < n; col++) {
        int row;

        for (row = n - 1; row >= 0; row--) {
            float rhs = (row == col) ? 1.0F : 0.0F;
            int k;

            for (k = row + 1; k < n; k++) {
                rhs -= factor[row + (k * lda)] * inverse[k + (col * lda)];
            }

            if (factor[row + (row * lda)] == 0.0F) {
                return row + 1;
            }

            inverse[row + (col * lda)] = rhs / factor[row + (row * lda)];
        }
    }

    return 0;
}

static int fb_sspgst_invert_lower(const float *factor, int lda, int n, float *inverse) {
    int col;

    fb_sspgst_zero_matrix(inverse, lda, n);

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            float rhs = (row == col) ? 1.0F : 0.0F;
            int k;

            for (k = 0; k < row; k++) {
                rhs -= factor[row + (k * lda)] * inverse[k + (col * lda)];
            }

            if (factor[row + (row * lda)] == 0.0F) {
                return row + 1;
            }

            inverse[row + (col * lda)] = rhs / factor[row + (row * lda)];
        }
    }

    return 0;
}

static void fb_sspgst_matmul(int n, const float *left, int lda_left, int left_transpose, const float *right,
                             int lda_right, int right_transpose, float *out, int lda_out) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            float accum = 0.0F;
            int k;

            for (k = 0; k < n; k++) {
                const float left_value = left_transpose ? left[k + (row * lda_left)] : left[row + (k * lda_left)];
                const float right_value = right_transpose ? right[col + (k * lda_right)] : right[k + (col * lda_right)];

                accum += left_value * right_value;
            }

            out[row + (col * lda_out)] = accum;
        }
    }
}

static void fb_sspgst_pack_symmetric_upper(float *ap, const float *src, int lda, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            ap[index++] = src[row + (col * lda)];
        }
    }
}

static void fb_sspgst_pack_symmetric_lower(float *ap, const float *src, int lda, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            ap[index++] = src[row + (col * lda)];
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void sspgst_(int *itype, char *uplo, int *n, float *ap, float *bp, int *info) {
    const int nn = *n;
    const int upper = (*uplo == 'U' || *uplo == 'u');
    const int full_lda = (nn > 1) ? nn : 1;
    float *full_a = NULL;
    float *full_factor = NULL;
    float *operand = NULL;
    float *temp = NULL;
    float *full_c = NULL;

    *info = 0;

    if (!fb_sspgst_valid_itype(*itype)) {
        *info = -1;
        return;
    }
    if (!fb_sspgst_valid_uplo(*uplo)) {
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

    full_a = (float *)calloc((size_t)full_lda * (size_t)nn, sizeof(float));
    full_factor = (float *)calloc((size_t)full_lda * (size_t)nn, sizeof(float));
    operand = (float *)calloc((size_t)full_lda * (size_t)nn, sizeof(float));
    temp = (float *)calloc((size_t)full_lda * (size_t)nn, sizeof(float));
    full_c = (float *)calloc((size_t)full_lda * (size_t)nn, sizeof(float));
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
        fb_sspgst_unpack_symmetric_upper(full_a, full_lda, ap, nn);
        fb_sspgst_unpack_factor_upper(full_factor, full_lda, bp, nn);
    } else {
        fb_sspgst_unpack_symmetric_lower(full_a, full_lda, ap, nn);
        fb_sspgst_unpack_factor_lower(full_factor, full_lda, bp, nn);
    }

    if (*itype == 1) {
        *info = upper ? fb_sspgst_invert_upper(full_factor, full_lda, nn, operand)
                      : fb_sspgst_invert_lower(full_factor, full_lda, nn, operand);
        if (*info == 0) {
            if (upper) {
                fb_sspgst_matmul(nn, full_a, full_lda, 0, operand, full_lda, 0, temp, full_lda);
                fb_sspgst_matmul(nn, operand, full_lda, 1, temp, full_lda, 0, full_c, full_lda);
            } else {
                fb_sspgst_matmul(nn, full_a, full_lda, 0, operand, full_lda, 1, temp, full_lda);
                fb_sspgst_matmul(nn, operand, full_lda, 0, temp, full_lda, 0, full_c, full_lda);
            }
        }
    } else {
        if (upper) {
            fb_sspgst_matmul(nn, full_a, full_lda, 0, full_factor, full_lda, 1, temp, full_lda);
            fb_sspgst_matmul(nn, full_factor, full_lda, 0, temp, full_lda, 0, full_c, full_lda);
        } else {
            fb_sspgst_matmul(nn, full_a, full_lda, 0, full_factor, full_lda, 0, temp, full_lda);
            fb_sspgst_matmul(nn, full_factor, full_lda, 1, temp, full_lda, 0, full_c, full_lda);
        }
    }

    if (*info == 0) {
        if (upper) {
            fb_sspgst_pack_symmetric_upper(ap, full_c, full_lda, nn);
        } else {
            fb_sspgst_pack_symmetric_lower(ap, full_c, full_lda, nn);
        }
    }

    free(full_a);
    free(full_factor);
    free(operand);
    free(temp);
    free(full_c);
}
