#include <blas_reference.h>

#include <stdint.h>
#include <stdlib.h>

static int fb_ssbgst_valid_vect(char vect) {
    return vect == 'N' || vect == 'n' || vect == 'V' || vect == 'v';
}

static int fb_ssbgst_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_ssbgst_wants_x(char vect) {
    return vect == 'V' || vect == 'v';
}

static void fb_ssbgst_zero_matrix(float *matrix, int lda, int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            matrix[row + (col * lda)] = 0.0F;
        }
    }
}

static void fb_ssbgst_unpack_symmetric_upper(float *dst, int lda, const float *ab, int ldab, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_start = (col > kd) ? (col - kd) : 0;
        int row;

        for (row = row_start; row <= col; row++) {
            const float value = ab[(kd + row - col) + (col * ldab)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = value;
        }
    }
}

static void fb_ssbgst_unpack_symmetric_lower(float *dst, int lda, const float *ab, int ldab, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_end = ((col + kd) < (n - 1)) ? (col + kd) : (n - 1);
        int row;

        for (row = col; row <= row_end; row++) {
            const float value = ab[(row - col) + (col * ldab)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = value;
        }
    }
}

static void fb_ssbgst_unpack_factor_upper(float *dst, int lda, const float *bb, int ldbb, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_start = (col > kd) ? (col - kd) : 0;
        int row;

        for (row = row_start; row <= col; row++) {
            dst[row + (col * lda)] = bb[(kd + row - col) + (col * ldbb)];
        }
    }
}

static void fb_ssbgst_unpack_factor_lower(float *dst, int lda, const float *bb, int ldbb, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_end = ((col + kd) < (n - 1)) ? (col + kd) : (n - 1);
        int row;

        for (row = col; row <= row_end; row++) {
            dst[row + (col * lda)] = bb[(row - col) + (col * ldbb)];
        }
    }
}

static int fb_ssbgst_invert_upper(const float *factor, int lda, int n, float *inverse) {
    int col;

    fb_ssbgst_zero_matrix(inverse, lda, n);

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

static int fb_ssbgst_invert_lower(const float *factor, int lda, int n, float *inverse) {
    int col;

    fb_ssbgst_zero_matrix(inverse, lda, n);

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

static void fb_ssbgst_matmul(int n, const float *left, int lda_left, int left_transpose, const float *right,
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

static void fb_ssbgst_pack_symmetric_upper(float *ab, int ldab, const float *src, int lda, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int band_row;

        for (band_row = 0; band_row < ldab; band_row++) {
            ab[band_row + (col * ldab)] = 0.0F;
        }

        {
            int row_start = (col > kd) ? (col - kd) : 0;
            int row;

            for (row = row_start; row <= col; row++) {
                ab[(kd + row - col) + (col * ldab)] = src[row + (col * lda)];
            }
        }
    }
}

static void fb_ssbgst_pack_symmetric_lower(float *ab, int ldab, const float *src, int lda, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int band_row;

        for (band_row = 0; band_row < ldab; band_row++) {
            ab[band_row + (col * ldab)] = 0.0F;
        }

        {
            int row_end = ((col + kd) < (n - 1)) ? (col + kd) : (n - 1);
            int row;

            for (row = col; row <= row_end; row++) {
                ab[(row - col) + (col * ldab)] = src[row + (col * lda)];
            }
        }
    }
}

/* SSBGST - Reduce a real symmetric-definite banded generalized eigenproblem to standard form. */
LAPACK_KERNEL FBR_EXPORT void ssbgst_(char *vect, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb,
                                      int *ldbb, float *x, int *ldx, float *work, int *info) {
    const int nn = *n;
    const int want_x = fb_ssbgst_wants_x(vect[0]);
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    const int full_lda = (nn > 1) ? nn : 1;
    const int min_dim = (nn > 1) ? nn : 1;
    const int min_ldx = want_x ? min_dim : 1;
    float *full_a = NULL;
    float *full_factor = NULL;
    float *full_x = NULL;
    float *temp = NULL;
    float *full_c = NULL;

    *info = 0;

    if (!fb_ssbgst_valid_vect(vect[0])) {
        *info = -1;
        return;
    }
    if (!fb_ssbgst_valid_uplo(uplo[0])) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
        return;
    }
    if (*ka < 0) {
        *info = -4;
        return;
    }
    if (*kb < 0 || *kb > *ka) {
        *info = -5;
        return;
    }
    if (*ldab < (*ka + 1)) {
        *info = -7;
        return;
    }
    if (*ldbb < (*kb + 1)) {
        *info = -9;
        return;
    }
    if (*ldx < min_ldx) {
        *info = -11;
        return;
    }
    if (nn == 0) {
        return;
    }

    full_a = (float *)calloc((size_t)full_lda * (size_t)nn, sizeof(float));
    full_factor = (float *)calloc((size_t)full_lda * (size_t)nn, sizeof(float));
    full_x = (float *)calloc((size_t)full_lda * (size_t)nn, sizeof(float));
    temp = (float *)calloc((size_t)full_lda * (size_t)nn, sizeof(float));
    full_c = (float *)calloc((size_t)full_lda * (size_t)nn, sizeof(float));
    if (full_a == NULL || full_factor == NULL || full_x == NULL || temp == NULL || full_c == NULL) {
        free(full_a);
        free(full_factor);
        free(full_x);
        free(temp);
        free(full_c);
        *info = -100;
        return;
    }

    if (upper) {
        fb_ssbgst_unpack_symmetric_upper(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_ssbgst_unpack_factor_upper(full_factor, full_lda, bb, *ldbb, nn, *kb);
        *info = fb_ssbgst_invert_upper(full_factor, full_lda, nn, full_x);
    } else {
        fb_ssbgst_unpack_symmetric_lower(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_ssbgst_unpack_factor_lower(full_factor, full_lda, bb, *ldbb, nn, *kb);
        *info = fb_ssbgst_invert_lower(full_factor, full_lda, nn, full_x);
    }
    if (*info != 0) {
        free(full_a);
        free(full_factor);
        free(full_x);
        free(temp);
        free(full_c);
        return;
    }

    if (upper) {
        fb_ssbgst_matmul(nn, full_a, full_lda, 0, full_x, full_lda, 0, temp, full_lda);
        fb_ssbgst_matmul(nn, full_x, full_lda, 1, temp, full_lda, 0, full_c, full_lda);
        fb_ssbgst_pack_symmetric_upper(ab, *ldab, full_c, full_lda, nn, *ka);
    } else {
        fb_ssbgst_matmul(nn, full_a, full_lda, 0, full_x, full_lda, 1, temp, full_lda);
        fb_ssbgst_matmul(nn, full_x, full_lda, 0, temp, full_lda, 0, full_c, full_lda);
        fb_ssbgst_pack_symmetric_lower(ab, *ldab, full_c, full_lda, nn, *ka);
    }

    if (want_x) {
        int col;

        for (col = 0; col < nn; col++) {
            int row;

            for (row = 0; row < nn; row++) {
                x[row + (col * (*ldx))] = full_x[row + (col * full_lda)];
            }
        }
    }

    free(full_a);
    free(full_factor);
    free(full_x);
    free(temp);
    free(full_c);
    (void)work;
}
