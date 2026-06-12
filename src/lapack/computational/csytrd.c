#include <blas_reference.h>

static float _Complex fb_csytrd_get_upper(const float _Complex *a, int lda, int row, int col) {
    return (row <= col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

static float _Complex fb_csytrd_get_lower(const float _Complex *a, int lda, int row, int col) {
    return (row >= col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

static void fb_csytrd_generate_reflector(int n, float _Complex *alpha, float _Complex *x, int incx,
                                         float _Complex *tau) {
    float _Complex sigma = 0.0F + (0.0F * _Complex_I);
    float _Complex alpha_value;
    float _Complex beta;
    float _Complex root;
    float _Complex denominator;
    int has_tail = 0;
    int i;

    *tau = 0.0F + (0.0F * _Complex_I);
    if (n <= 1) {
        return;
    }

    for (i = 0; i < n - 1; ++i) {
        const float _Complex entry = x[i * incx];

        sigma += entry * entry;
        if (cabsf(entry) > 0.0F) {
            has_tail = 1;
        }
    }
    if (!has_tail) {
        return;
    }

    alpha_value = *alpha;
    root = csqrtf((alpha_value * alpha_value) + sigma);
    beta = (cabsf(alpha_value - root) >= cabsf(alpha_value + root)) ? root : -root;
    if (cabsf(beta) == 0.0F) {
        return;
    }

    denominator = alpha_value - beta;
    if (cabsf(denominator) == 0.0F) {
        beta = -beta;
        denominator = alpha_value - beta;
        if (cabsf(denominator) == 0.0F) {
            return;
        }
    }

    *tau = (beta - alpha_value) / beta;
    for (i = 0; i < n - 1; ++i) {
        x[i * incx] /= denominator;
    }
    *alpha = beta;
}

static void fb_csytrd_reduce_upper(int n, float _Complex *a, int lda, float _Complex *d, float _Complex *e,
                                   float _Complex *tau, float _Complex *work) {
    int i;

    for (i = n - 1; i > 0; --i) {
        float _Complex taui;
        float _Complex saved_beta;
        float _Complex correction;
        int row;
        int col;

        fb_csytrd_generate_reflector(i, &a[(i - 1) + (i * lda)], &a[i * lda], 1, &tau[i - 1]);
        taui = tau[i - 1];
        e[i - 1] = a[(i - 1) + (i * lda)];
        d[i] = a[i + (i * lda)];

        if (cabsf(taui) == 0.0F) {
            continue;
        }

        saved_beta = a[(i - 1) + (i * lda)];
        a[(i - 1) + (i * lda)] = 1.0F + (0.0F * _Complex_I);

        for (row = 0; row < i; ++row) {
            float _Complex sum = 0.0F + (0.0F * _Complex_I);

            for (col = 0; col < i; ++col) {
                sum += fb_csytrd_get_upper(a, lda, row, col) * a[col + (i * lda)];
            }
            work[row] = taui * sum;
        }

        correction = 0.0F + (0.0F * _Complex_I);
        for (row = 0; row < i; ++row) {
            correction += a[row + (i * lda)] * work[row];
        }
        correction *= -0.5F * taui;
        for (row = 0; row < i; ++row) {
            work[row] += correction * a[row + (i * lda)];
        }

        for (col = 0; col < i; ++col) {
            for (row = 0; row <= col; ++row) {
                a[row + (col * lda)] -= (a[row + (i * lda)] * work[col]) + (work[row] * a[col + (i * lda)]);
            }
        }

        a[(i - 1) + (i * lda)] = saved_beta;
    }

    d[0] = a[0];
}

static void fb_csytrd_reduce_lower(int n, float _Complex *a, int lda, float _Complex *d, float _Complex *e,
                                   float _Complex *tau, float _Complex *work) {
    int i;

    for (i = 0; i < n - 1; ++i) {
        const int m = n - i - 1;
        float _Complex taui;
        float _Complex saved_beta;
        float _Complex correction;
        int row_offset;
        int col_offset;

        fb_csytrd_generate_reflector(m, &a[(i + 1) + (i * lda)], &a[(i + 2) + (i * lda)], 1, &tau[i]);
        taui = tau[i];
        e[i] = a[(i + 1) + (i * lda)];
        d[i] = a[i + (i * lda)];

        if (cabsf(taui) == 0.0F) {
            continue;
        }

        saved_beta = a[(i + 1) + (i * lda)];
        a[(i + 1) + (i * lda)] = 1.0F + (0.0F * _Complex_I);

        for (row_offset = 0; row_offset < m; ++row_offset) {
            const int row = i + 1 + row_offset;
            float _Complex sum = 0.0F + (0.0F * _Complex_I);

            for (col_offset = 0; col_offset < m; ++col_offset) {
                const int col = i + 1 + col_offset;

                sum += fb_csytrd_get_lower(a, lda, row, col) * a[col + (i * lda)];
            }
            work[row_offset] = taui * sum;
        }

        correction = 0.0F + (0.0F * _Complex_I);
        for (row_offset = 0; row_offset < m; ++row_offset) {
            correction += a[(i + 1 + row_offset) + (i * lda)] * work[row_offset];
        }
        correction *= -0.5F * taui;
        for (row_offset = 0; row_offset < m; ++row_offset) {
            work[row_offset] += correction * a[(i + 1 + row_offset) + (i * lda)];
        }

        for (col_offset = 0; col_offset < m; ++col_offset) {
            const int col = i + 1 + col_offset;

            for (row_offset = col_offset; row_offset < m; ++row_offset) {
                const int row = i + 1 + row_offset;

                a[row + (col * lda)] -=
                    (a[row + (i * lda)] * work[col_offset]) + (work[row_offset] * a[col + (i * lda)]);
            }
        }

        a[(i + 1) + (i * lda)] = saved_beta;
    }

    d[n - 1] = a[(n - 1) + ((n - 1) * lda)];
}

/* CSYTRD - Reduce complex symmetric matrix to tridiagonal form. */
LAPACK_KERNEL FBR_EXPORT void csytrd_(char *uplo, int *n, float _Complex *a, int *lda,
    float _Complex *d, float _Complex *e, float _Complex *tau, float _Complex *work,
    int *lwork, int *info) {
    int n_val = *n;
    int lda_val = *lda;
    int min_lwork;

    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (lda_val < ((n_val > 0) ? n_val : 1)) {
        *info = -4;
        return;
    }
    if (*lwork == -1) {
        if (work) {
            work[0] = (float _Complex)((n_val > 0) ? (n_val * 32) : 1);
        }
        return;
    }
    min_lwork = (n_val > 1) ? n_val : 1;
    if (*lwork < min_lwork) {
        *info = -9;
        return;
    }
    if (n_val <= 0) {
        return;
    }
    if (n_val == 1) {
        d[0] = a[0];
        return;
    }

    if (*uplo == 'U' || *uplo == 'u') {
        fb_csytrd_reduce_upper(n_val, a, lda_val, d, e, tau, work);
    } else {
        fb_csytrd_reduce_lower(n_val, a, lda_val, d, e, tau, work);
    }
}
