#include <blas_reference.h>

#include <stdint.h>
#include <stdlib.h>

static int fb_dsbgst_valid_vect(char vect) {
    return vect == 'N' || vect == 'n' || vect == 'V' || vect == 'v';
}

static int fb_dsbgst_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_dsbgst_wants_x(char vect) {
    return vect == 'V' || vect == 'v';
}

static void fb_dsbgst_zero_matrix(double *matrix, int lda, int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            matrix[row + (col * lda)] = 0.0;
        }
    }
}

static void fb_dsbgst_unpack_symmetric_upper(double *dst, int lda, const double *ab, int ldab, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_start = (col > kd) ? (col - kd) : 0;
        int row;

        for (row = row_start; row <= col; row++) {
            const double value = ab[(kd + row - col) + (col * ldab)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = value;
        }
    }
}

static void fb_dsbgst_unpack_symmetric_lower(double *dst, int lda, const double *ab, int ldab, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_end = ((col + kd) < (n - 1)) ? (col + kd) : (n - 1);
        int row;

        for (row = col; row <= row_end; row++) {
            const double value = ab[(row - col) + (col * ldab)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = value;
        }
    }
}

static void fb_dsbgst_unpack_factor_upper(double *dst, int lda, const double *bb, int ldbb, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_start = (col > kd) ? (col - kd) : 0;
        int row;

        for (row = row_start; row <= col; row++) {
            dst[row + (col * lda)] = bb[(kd + row - col) + (col * ldbb)];
        }
    }
}

static void fb_dsbgst_unpack_factor_lower(double *dst, int lda, const double *bb, int ldbb, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_end = ((col + kd) < (n - 1)) ? (col + kd) : (n - 1);
        int row;

        for (row = col; row <= row_end; row++) {
            dst[row + (col * lda)] = bb[(row - col) + (col * ldbb)];
        }
    }
}

static int fb_dsbgst_invert_upper(const double *factor, int lda, int n, double *inverse) {
    int col;

    fb_dsbgst_zero_matrix(inverse, lda, n);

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

static int fb_dsbgst_invert_lower(const double *factor, int lda, int n, double *inverse) {
    int col;

    fb_dsbgst_zero_matrix(inverse, lda, n);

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

static void fb_dsbgst_matmul(int n, const double *left, int lda_left, int left_transpose, const double *right,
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

static void fb_dsbgst_pack_symmetric_upper(double *ab, int ldab, const double *src, int lda, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int band_row;

        for (band_row = 0; band_row < ldab; band_row++) {
            ab[band_row + (col * ldab)] = 0.0;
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

static void fb_dsbgst_pack_symmetric_lower(double *ab, int ldab, const double *src, int lda, int n, int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int band_row;

        for (band_row = 0; band_row < ldab; band_row++) {
            ab[band_row + (col * ldab)] = 0.0;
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

/* DSBGST - Reduce a real symmetric-definite banded generalized eigenproblem to standard form. */
LAPACK_KERNEL FBR_EXPORT void dsbgst_(char *vect, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab,
                                      double *bb, int *ldbb, double *x, int *ldx, double *work, int *info) {
    const int nn = *n;
    const int want_x = fb_dsbgst_wants_x(vect[0]);
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    const int full_lda = (nn > 1) ? nn : 1;
    const int min_dim = (nn > 1) ? nn : 1;
    const int min_ldx = want_x ? min_dim : 1;
    double *full_a = NULL;
    double *full_factor = NULL;
    double *full_x = NULL;
    double *temp = NULL;
    double *full_c = NULL;

    *info = 0;

    if (!fb_dsbgst_valid_vect(vect[0])) {
        *info = -1;
        return;
    }
    if (!fb_dsbgst_valid_uplo(uplo[0])) {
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

    full_a = (double *)calloc((size_t)full_lda * (size_t)nn, sizeof(double));
    full_factor = (double *)calloc((size_t)full_lda * (size_t)nn, sizeof(double));
    full_x = (double *)calloc((size_t)full_lda * (size_t)nn, sizeof(double));
    temp = (double *)calloc((size_t)full_lda * (size_t)nn, sizeof(double));
    full_c = (double *)calloc((size_t)full_lda * (size_t)nn, sizeof(double));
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
        fb_dsbgst_unpack_symmetric_upper(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_dsbgst_unpack_factor_upper(full_factor, full_lda, bb, *ldbb, nn, *kb);
        *info = fb_dsbgst_invert_upper(full_factor, full_lda, nn, full_x);
    } else {
        fb_dsbgst_unpack_symmetric_lower(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_dsbgst_unpack_factor_lower(full_factor, full_lda, bb, *ldbb, nn, *kb);
        *info = fb_dsbgst_invert_lower(full_factor, full_lda, nn, full_x);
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
        fb_dsbgst_matmul(nn, full_a, full_lda, 0, full_x, full_lda, 0, temp, full_lda);
        fb_dsbgst_matmul(nn, full_x, full_lda, 1, temp, full_lda, 0, full_c, full_lda);
        fb_dsbgst_pack_symmetric_upper(ab, *ldab, full_c, full_lda, nn, *ka);
    } else {
        fb_dsbgst_matmul(nn, full_a, full_lda, 0, full_x, full_lda, 1, temp, full_lda);
        fb_dsbgst_matmul(nn, full_x, full_lda, 0, temp, full_lda, 0, full_c, full_lda);
        fb_dsbgst_pack_symmetric_lower(ab, *ldab, full_c, full_lda, nn, *ka);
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
