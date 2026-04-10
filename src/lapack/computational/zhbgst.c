#include <blas_reference.h>

#include <stdlib.h>

static int fb_zhbgst_valid_vect(char vect) {
    return vect == 'N' || vect == 'n' || vect == 'V' || vect == 'v';
}

static int fb_zhbgst_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_zhbgst_wants_x(char vect) {
    return vect == 'V' || vect == 'v';
}

static void fb_zhbgst_zero_matrix(double _Complex *matrix, int lda, int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            matrix[row + (col * lda)] = 0.0 + (0.0 * _Complex_I);
        }
    }
}

static void fb_zhbgst_unpack_hermitian_upper(double _Complex *dst, int lda, const double _Complex *ab, int ldab, int n,
                                             int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_start = (col > kd) ? (col - kd) : 0;
        int row;

        for (row = row_start; row <= col; row++) {
            const double _Complex value = ab[(kd + row - col) + (col * ldab)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? (creal(value) + (0.0 * _Complex_I)) : conj(value);
        }
    }
}

static void fb_zhbgst_unpack_hermitian_lower(double _Complex *dst, int lda, const double _Complex *ab, int ldab, int n,
                                             int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_end = ((col + kd) < (n - 1)) ? (col + kd) : (n - 1);
        int row;

        for (row = col; row <= row_end; row++) {
            const double _Complex value = ab[(row - col) + (col * ldab)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? (creal(value) + (0.0 * _Complex_I)) : conj(value);
        }
    }
}

static void fb_zhbgst_unpack_factor_upper(double _Complex *dst, int lda, const double _Complex *bb, int ldbb, int n,
                                          int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_start = (col > kd) ? (col - kd) : 0;
        int row;

        for (row = row_start; row <= col; row++) {
            dst[row + (col * lda)] = bb[(kd + row - col) + (col * ldbb)];
        }
    }
}

static void fb_zhbgst_unpack_factor_lower(double _Complex *dst, int lda, const double _Complex *bb, int ldbb, int n,
                                          int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int row_end = ((col + kd) < (n - 1)) ? (col + kd) : (n - 1);
        int row;

        for (row = col; row <= row_end; row++) {
            dst[row + (col * lda)] = bb[(row - col) + (col * ldbb)];
        }
    }
}

static int fb_zhbgst_invert_upper(const double _Complex *factor, int lda, int n, double _Complex *inverse) {
    int col;

    fb_zhbgst_zero_matrix(inverse, lda, n);

    for (col = 0; col < n; col++) {
        int row;

        for (row = n - 1; row >= 0; row--) {
            double _Complex rhs = (row == col) ? (1.0 + (0.0 * _Complex_I)) : (0.0 + (0.0 * _Complex_I));
            int k;

            for (k = row + 1; k < n; k++) {
                rhs -= factor[row + (k * lda)] * inverse[k + (col * lda)];
            }

            if (cabs(factor[row + (row * lda)]) == 0.0) {
                return row + 1;
            }

            inverse[row + (col * lda)] = rhs / factor[row + (row * lda)];
        }
    }

    return 0;
}

static int fb_zhbgst_invert_lower(const double _Complex *factor, int lda, int n, double _Complex *inverse) {
    int col;

    fb_zhbgst_zero_matrix(inverse, lda, n);

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            double _Complex rhs = (row == col) ? (1.0 + (0.0 * _Complex_I)) : (0.0 + (0.0 * _Complex_I));
            int k;

            for (k = 0; k < row; k++) {
                rhs -= factor[row + (k * lda)] * inverse[k + (col * lda)];
            }

            if (cabs(factor[row + (row * lda)]) == 0.0) {
                return row + 1;
            }

            inverse[row + (col * lda)] = rhs / factor[row + (row * lda)];
        }
    }

    return 0;
}

static void fb_zhbgst_matmul(int n, const double _Complex *left, int lda_left, int left_conj_transpose,
                             const double _Complex *right, int lda_right, int right_conj_transpose,
                             double _Complex *out, int lda_out) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            double _Complex accum = 0.0 + (0.0 * _Complex_I);
            int k;

            for (k = 0; k < n; k++) {
                const double _Complex left_value =
                    left_conj_transpose ? conj(left[k + (row * lda_left)]) : left[row + (k * lda_left)];
                const double _Complex right_value =
                    right_conj_transpose ? conj(right[col + (k * lda_right)]) : right[k + (col * lda_right)];

                accum += left_value * right_value;
            }

            out[row + (col * lda_out)] = accum;
        }
    }
}

static void fb_zhbgst_pack_hermitian_upper(double _Complex *ab, int ldab, const double _Complex *src, int lda, int n,
                                           int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int band_row;

        for (band_row = 0; band_row < ldab; band_row++) {
            ab[band_row + (col * ldab)] = 0.0 + (0.0 * _Complex_I);
        }

        {
            int row_start = (col > kd) ? (col - kd) : 0;
            int row;

            for (row = row_start; row <= col; row++) {
                const double _Complex value = src[row + (col * lda)];

                ab[(kd + row - col) + (col * ldab)] = (row == col) ? (creal(value) + (0.0 * _Complex_I)) : value;
            }
        }
    }
}

static void fb_zhbgst_pack_hermitian_lower(double _Complex *ab, int ldab, const double _Complex *src, int lda, int n,
                                           int kd) {
    int col;

    for (col = 0; col < n; col++) {
        int band_row;

        for (band_row = 0; band_row < ldab; band_row++) {
            ab[band_row + (col * ldab)] = 0.0 + (0.0 * _Complex_I);
        }

        {
            int row_end = ((col + kd) < (n - 1)) ? (col + kd) : (n - 1);
            int row;

            for (row = col; row <= row_end; row++) {
                const double _Complex value = src[row + (col * lda)];

                ab[(row - col) + (col * ldab)] = (row == col) ? (creal(value) + (0.0 * _Complex_I)) : value;
            }
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void zhbgst_(char *vect, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
                                      double _Complex *bb, int *ldbb, double _Complex *x, int *ldx,
                                      double _Complex *work, double *rwork, int *info) {
    const int nn = *n;
    const int want_x = fb_zhbgst_wants_x(vect[0]);
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    const int full_lda = (nn > 1) ? nn : 1;
    const int min_dim = (nn > 1) ? nn : 1;
    const int min_ldx = want_x ? min_dim : 1;
    double _Complex *full_a = NULL;
    double _Complex *full_factor = NULL;
    double _Complex *full_x = NULL;
    double _Complex *temp = NULL;
    double _Complex *full_c = NULL;

    *info = 0;

    if (!fb_zhbgst_valid_vect(vect[0])) {
        *info = -1;
        return;
    }
    if (!fb_zhbgst_valid_uplo(uplo[0])) {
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

    full_a = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
    full_factor = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
    full_x = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
    temp = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
    full_c = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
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
        fb_zhbgst_unpack_hermitian_upper(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_zhbgst_unpack_factor_upper(full_factor, full_lda, bb, *ldbb, nn, *kb);
        *info = fb_zhbgst_invert_upper(full_factor, full_lda, nn, full_x);
    } else {
        fb_zhbgst_unpack_hermitian_lower(full_a, full_lda, ab, *ldab, nn, *ka);
        fb_zhbgst_unpack_factor_lower(full_factor, full_lda, bb, *ldbb, nn, *kb);
        *info = fb_zhbgst_invert_lower(full_factor, full_lda, nn, full_x);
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
        fb_zhbgst_matmul(nn, full_a, full_lda, 0, full_x, full_lda, 0, temp, full_lda);
        fb_zhbgst_matmul(nn, full_x, full_lda, 1, temp, full_lda, 0, full_c, full_lda);
        fb_zhbgst_pack_hermitian_upper(ab, *ldab, full_c, full_lda, nn, *ka);
    } else {
        fb_zhbgst_matmul(nn, full_a, full_lda, 0, full_x, full_lda, 1, temp, full_lda);
        fb_zhbgst_matmul(nn, full_x, full_lda, 0, temp, full_lda, 0, full_c, full_lda);
        fb_zhbgst_pack_hermitian_lower(ab, *ldab, full_c, full_lda, nn, *ka);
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
    (void)rwork;
}
