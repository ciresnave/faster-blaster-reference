#include <blas_reference.h>

#include <stdlib.h>

static int fb_zhegst_valid_itype(int itype) {
    return itype >= 1 && itype <= 3;
}

static int fb_zhegst_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static void fb_zhegst_zero_matrix(double _Complex *matrix, int lda, int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            matrix[row + (col * lda)] = 0.0 + (0.0 * _Complex_I);
        }
    }
}

static void fb_zhegst_unpack_hermitian_upper(double _Complex *dst, int lda, const double _Complex *src, int ldsrc,
                                             int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            const double _Complex value = src[row + (col * ldsrc)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? (creal(value) + (0.0 * _Complex_I)) : conj(value);
        }
    }
}

static void fb_zhegst_unpack_hermitian_lower(double _Complex *dst, int lda, const double _Complex *src, int ldsrc,
                                             int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            const double _Complex value = src[row + (col * ldsrc)];

            dst[row + (col * lda)] = value;
            dst[col + (row * lda)] = (row == col) ? (creal(value) + (0.0 * _Complex_I)) : conj(value);
        }
    }
}

static void fb_zhegst_unpack_factor_upper(double _Complex *dst, int lda, const double _Complex *src, int ldsrc, int n) {
    int col;

    fb_zhegst_zero_matrix(dst, lda, n);

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            dst[row + (col * lda)] = src[row + (col * ldsrc)];
        }
    }
}

static void fb_zhegst_unpack_factor_lower(double _Complex *dst, int lda, const double _Complex *src, int ldsrc, int n) {
    int col;

    fb_zhegst_zero_matrix(dst, lda, n);

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            dst[row + (col * lda)] = src[row + (col * ldsrc)];
        }
    }
}

static int fb_zhegst_invert_upper(const double _Complex *factor, int lda, int n, double _Complex *inverse) {
    int col;

    fb_zhegst_zero_matrix(inverse, lda, n);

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

static int fb_zhegst_invert_lower(const double _Complex *factor, int lda, int n, double _Complex *inverse) {
    int col;

    fb_zhegst_zero_matrix(inverse, lda, n);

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

static void fb_zhegst_matmul(int n, const double _Complex *left, int lda_left, int left_conj_transpose,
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

static void fb_zhegst_store_hermitian_upper(double _Complex *dst, int lddst, const double _Complex *src, int lda,
                                            int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row <= col; row++) {
            const double _Complex value = src[row + (col * lda)];

            dst[row + (col * lddst)] = (row == col) ? (creal(value) + (0.0 * _Complex_I)) : value;
            dst[col + (row * lddst)] = (row == col) ? (creal(value) + (0.0 * _Complex_I)) : conj(value);
        }
    }
}

static void fb_zhegst_store_hermitian_lower(double _Complex *dst, int lddst, const double _Complex *src, int lda,
                                            int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = col; row < n; row++) {
            const double _Complex value = src[row + (col * lda)];

            dst[row + (col * lddst)] = (row == col) ? (creal(value) + (0.0 * _Complex_I)) : value;
            dst[col + (row * lddst)] = (row == col) ? (creal(value) + (0.0 * _Complex_I)) : conj(value);
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void zhegst_(int *itype, const char *uplo, int *n, double _Complex *a, int *lda,
                                      const double _Complex *b, int *ldb, int *info) {
    const int nn = (n != NULL) ? *n : 0;
    const int upper = (uplo != NULL) && (uplo[0] == 'U' || uplo[0] == 'u');
    const int full_lda = (nn > 1) ? nn : 1;
    double _Complex *full_a = NULL;
    double _Complex *full_factor = NULL;
    double _Complex *operand = NULL;
    double _Complex *temp = NULL;
    double _Complex *full_c = NULL;

    if (info == NULL) {
        return;
    }
    *info = 0;
    if (itype == NULL || uplo == NULL || n == NULL || a == NULL || lda == NULL || b == NULL || ldb == NULL) {
        return;
    }
    if (!fb_zhegst_valid_itype(*itype)) {
        *info = -1;
        return;
    }
    if (!fb_zhegst_valid_uplo(uplo[0])) {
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

    full_a = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
    full_factor = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
    operand = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
    temp = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
    full_c = (double _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(double _Complex));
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
        fb_zhegst_unpack_hermitian_upper(full_a, full_lda, a, *lda, nn);
        fb_zhegst_unpack_factor_upper(full_factor, full_lda, b, *ldb, nn);
    } else {
        fb_zhegst_unpack_hermitian_lower(full_a, full_lda, a, *lda, nn);
        fb_zhegst_unpack_factor_lower(full_factor, full_lda, b, *ldb, nn);
    }

    if (*itype == 1) {
        *info = upper ? fb_zhegst_invert_upper(full_factor, full_lda, nn, operand)
                      : fb_zhegst_invert_lower(full_factor, full_lda, nn, operand);
        if (*info == 0) {
            if (upper) {
                fb_zhegst_matmul(nn, full_a, full_lda, 0, operand, full_lda, 0, temp, full_lda);
                fb_zhegst_matmul(nn, operand, full_lda, 1, temp, full_lda, 0, full_c, full_lda);
            } else {
                fb_zhegst_matmul(nn, full_a, full_lda, 0, operand, full_lda, 1, temp, full_lda);
                fb_zhegst_matmul(nn, operand, full_lda, 0, temp, full_lda, 0, full_c, full_lda);
            }
        }
    } else if (*itype == 2) {
        if (upper) {
            fb_zhegst_matmul(nn, full_a, full_lda, 0, full_factor, full_lda, 1, temp, full_lda);
            fb_zhegst_matmul(nn, full_factor, full_lda, 0, temp, full_lda, 0, full_c, full_lda);
        } else {
            fb_zhegst_matmul(nn, full_a, full_lda, 0, full_factor, full_lda, 0, temp, full_lda);
            fb_zhegst_matmul(nn, full_factor, full_lda, 1, temp, full_lda, 0, full_c, full_lda);
        }
    } else {
        if (upper) {
            fb_zhegst_matmul(nn, full_a, full_lda, 0, full_factor, full_lda, 0, temp, full_lda);
            fb_zhegst_matmul(nn, full_factor, full_lda, 1, temp, full_lda, 0, full_c, full_lda);
        } else {
            fb_zhegst_matmul(nn, full_a, full_lda, 0, full_factor, full_lda, 1, temp, full_lda);
            fb_zhegst_matmul(nn, full_factor, full_lda, 0, temp, full_lda, 0, full_c, full_lda);
        }
    }

    if (*info == 0) {
        if (upper) {
            fb_zhegst_store_hermitian_upper(a, *lda, full_c, full_lda, nn);
        } else {
            fb_zhegst_store_hermitian_lower(a, *lda, full_c, full_lda, nn);
        }
    }

    free(full_a);
    free(full_factor);
    free(operand);
    free(temp);
    free(full_c);
}
