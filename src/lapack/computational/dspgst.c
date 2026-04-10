#include <blas_reference.h>

#include <stdlib.h>

static int fb_dspgst_valid_itype(int itype) {
    return itype >= 1 && itype <= 3;
}

static int fb_dspgst_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static void fb_dspgst_zero_matrix(double *matrix, int lda, int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            matrix[row + (col * lda)] = 0.0;
        }
    }
}

static void fb_dspgst_unpack_symmetric_upper(double *dst, int lda, const double *ap, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            const double value = ap[index++];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = value;
        }
    }
}

static void fb_dspgst_unpack_symmetric_lower(double *dst, int lda, const double *ap, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            const double value = ap[index++];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = value;
        }
    }
}

static void fb_dspgst_unpack_factor_upper(double *dst, int lda, const double *bp, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            dst[row + (col * lda)] = bp[index++];
        }
    }
}

static void fb_dspgst_unpack_factor_lower(double *dst, int lda, const double *bp, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            dst[row + (col * lda)] = bp[index++];
        }
    }
}

static int fb_dspgst_invert_upper(const double *factor, int lda, int n, double *inverse) {
    int col;

    fb_dspgst_zero_matrix(inverse, lda, n);

    for (col = 0; col < n; col++) {
        int row;

        for (row = n - 1; row >= 0; row--) {
            double rhs = (row == col) ? 1.0 : 0.0;
            int k;

            for (k = row + 1; k < n; k++) {
                rhs -= factor[row + (k * lda)] * inverse[k + (col * lda)];
            }

            if (factor[row + (row * lda)] == 0.0) {
                return row + 1;
            }

            inverse[row + (col * lda)] = rhs / factor[row + (row * lda)];
        }
    }

    return 0;
}

static int fb_dspgst_invert_lower(const double *factor, int lda, int n, double *inverse) {
    int col;

    fb_dspgst_zero_matrix(inverse, lda, n);

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            double rhs = (row == col) ? 1.0 : 0.0;
            int k;

            for (k = 0; k < row; k++) {
                rhs -= factor[row + (k * lda)] * inverse[k + (col * lda)];
            }

            if (factor[row + (row * lda)] == 0.0) {
                return row + 1;
            }

            inverse[row + (col * lda)] = rhs / factor[row + (row * lda)];
        }
    }

    return 0;
}

static void fb_dspgst_matmul(int n, const double *left, int lda_left, int left_transpose, const double *right,
                             int lda_right, int right_transpose, double *out, int lda_out) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            double accum = 0.0;
            int k;

            for (k = 0; k < n; k++) {
                const double left_value = left_transpose ? left[k + (row * lda_left)] : left[row + (k * lda_left)];
                const double right_value =
                    right_transpose ? right[col + (k * lda_right)] : right[k + (col * lda_right)];

                accum += left_value * right_value;
            }

            out[row + (col * lda_out)] = accum;
        }
    }
}

static void fb_dspgst_pack_symmetric_upper(double *ap, const double *src, int lda, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            ap[index++] = src[row + (col * lda)];
        }
    }
}

static void fb_dspgst_pack_symmetric_lower(double *ap, const double *src, int lda, int n) {
    int col;
    int index = 0;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            ap[index++] = src[row + (col * lda)];
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void dspgst_(int *itype, char *uplo, int *n, double *ap, double *bp, int *info) {
    const int nn = *n;
    const int upper = (*uplo == 'U' || *uplo == 'u');
    const int full_lda = (nn > 1) ? nn : 1;
    double *full_a = NULL;
    double *full_factor = NULL;
    double *operand = NULL;
    double *temp = NULL;
    double *full_c = NULL;

    *info = 0;

    if (!fb_dspgst_valid_itype(*itype)) {
        *info = -1;
        return;
    }
    if (!fb_dspgst_valid_uplo(*uplo)) {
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

    full_a = (double *)calloc((size_t)full_lda * (size_t)nn, sizeof(double));
    full_factor = (double *)calloc((size_t)full_lda * (size_t)nn, sizeof(double));
    operand = (double *)calloc((size_t)full_lda * (size_t)nn, sizeof(double));
    temp = (double *)calloc((size_t)full_lda * (size_t)nn, sizeof(double));
    full_c = (double *)calloc((size_t)full_lda * (size_t)nn, sizeof(double));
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
        fb_dspgst_unpack_symmetric_upper(full_a, full_lda, ap, nn);
        fb_dspgst_unpack_factor_upper(full_factor, full_lda, bp, nn);
    } else {
        fb_dspgst_unpack_symmetric_lower(full_a, full_lda, ap, nn);
        fb_dspgst_unpack_factor_lower(full_factor, full_lda, bp, nn);
    }

    if (*itype == 1) {
        *info = upper ? fb_dspgst_invert_upper(full_factor, full_lda, nn, operand)
                      : fb_dspgst_invert_lower(full_factor, full_lda, nn, operand);
        if (*info == 0) {
            if (upper) {
                fb_dspgst_matmul(nn, full_a, full_lda, 0, operand, full_lda, 0, temp, full_lda);
                fb_dspgst_matmul(nn, operand, full_lda, 1, temp, full_lda, 0, full_c, full_lda);
            } else {
                fb_dspgst_matmul(nn, full_a, full_lda, 0, operand, full_lda, 1, temp, full_lda);
                fb_dspgst_matmul(nn, operand, full_lda, 0, temp, full_lda, 0, full_c, full_lda);
            }
        }
    } else {
        if (upper) {
            fb_dspgst_matmul(nn, full_a, full_lda, 0, full_factor, full_lda, 1, temp, full_lda);
            fb_dspgst_matmul(nn, full_factor, full_lda, 0, temp, full_lda, 0, full_c, full_lda);
        } else {
            fb_dspgst_matmul(nn, full_a, full_lda, 0, full_factor, full_lda, 0, temp, full_lda);
            fb_dspgst_matmul(nn, full_factor, full_lda, 1, temp, full_lda, 0, full_c, full_lda);
        }
    }

    if (*info == 0) {
        if (upper) {
            fb_dspgst_pack_symmetric_upper(ap, full_c, full_lda, nn);
        } else {
            fb_dspgst_pack_symmetric_lower(ap, full_c, full_lda, nn);
        }
    }

    free(full_a);
    free(full_factor);
    free(operand);
    free(temp);
    free(full_c);
}
