#include <blas_reference.h>

static double _Complex fb_zsytrd_get_upper(const double _Complex *a, int lda, int row, int col) {
    return (row <= col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

static double _Complex fb_zsytrd_get_lower(const double _Complex *a, int lda, int row, int col) {
    return (row >= col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

static void fb_zsytrd_generate_reflector(int n, double _Complex *alpha, double _Complex *x, int incx,
                                         double _Complex *tau) {
    double _Complex sigma = 0.0 + (0.0 * _Complex_I);
    double _Complex alpha_value;
    double _Complex beta;
    double _Complex root;
    double _Complex denominator;
    int has_tail = 0;
    int i;

    *tau = 0.0 + (0.0 * _Complex_I);
    if (n <= 1) {
        return;
    }

    for (i = 0; i < n - 1; ++i) {
        const double _Complex entry = x[i * incx];

        sigma += entry * entry;
        if (cabs(entry) > 0.0) {
            has_tail = 1;
        }
    }
    if (!has_tail) {
        return;
    }

    alpha_value = *alpha;
    root = csqrt((alpha_value * alpha_value) + sigma);
    beta = (cabs(alpha_value - root) >= cabs(alpha_value + root)) ? root : -root;
    if (cabs(beta) == 0.0) {
        return;
    }

    denominator = alpha_value - beta;
    if (cabs(denominator) == 0.0) {
        beta = -beta;
        denominator = alpha_value - beta;
        if (cabs(denominator) == 0.0) {
            return;
        }
    }

    *tau = (beta - alpha_value) / beta;
    for (i = 0; i < n - 1; ++i) {
        x[i * incx] /= denominator;
    }
    *alpha = beta;
}

static void fb_zsytrd_reduce_upper(int n, double _Complex *a, int lda, double _Complex *d, double _Complex *e,
                                   double _Complex *tau, double _Complex *work) {
    int i;

    for (i = n - 1; i > 0; --i) {
        double _Complex taui;
        double _Complex saved_beta;
        double _Complex correction;
        int row;
        int col;

        fb_zsytrd_generate_reflector(i, &a[(i - 1) + (i * lda)], &a[i * lda], 1, &tau[i - 1]);
        taui = tau[i - 1];
        e[i - 1] = a[(i - 1) + (i * lda)];
        d[i] = a[i + (i * lda)];

        if (cabs(taui) == 0.0) {
            continue;
        }

        saved_beta = a[(i - 1) + (i * lda)];
        a[(i - 1) + (i * lda)] = 1.0 + (0.0 * _Complex_I);

        for (row = 0; row < i; ++row) {
            double _Complex sum = 0.0 + (0.0 * _Complex_I);

            for (col = 0; col < i; ++col) {
                sum += fb_zsytrd_get_upper(a, lda, row, col) * a[col + (i * lda)];
            }
            work[row] = taui * sum;
        }

        correction = 0.0 + (0.0 * _Complex_I);
        for (row = 0; row < i; ++row) {
            correction += a[row + (i * lda)] * work[row];
        }
        correction *= -0.5 * taui;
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

static void fb_zsytrd_reduce_lower(int n, double _Complex *a, int lda, double _Complex *d, double _Complex *e,
                                   double _Complex *tau, double _Complex *work) {
    int i;

    for (i = 0; i < n - 1; ++i) {
        const int m = n - i - 1;
        double _Complex taui;
        double _Complex saved_beta;
        double _Complex correction;
        int row_offset;
        int col_offset;

        fb_zsytrd_generate_reflector(m, &a[(i + 1) + (i * lda)], &a[(i + 2) + (i * lda)], 1, &tau[i]);
        taui = tau[i];
        e[i] = a[(i + 1) + (i * lda)];
        d[i] = a[i + (i * lda)];

        if (cabs(taui) == 0.0) {
            continue;
        }

        saved_beta = a[(i + 1) + (i * lda)];
        a[(i + 1) + (i * lda)] = 1.0 + (0.0 * _Complex_I);

        for (row_offset = 0; row_offset < m; ++row_offset) {
            const int row = i + 1 + row_offset;
            double _Complex sum = 0.0 + (0.0 * _Complex_I);

            for (col_offset = 0; col_offset < m; ++col_offset) {
                const int col = i + 1 + col_offset;

                sum += fb_zsytrd_get_lower(a, lda, row, col) * a[col + (i * lda)];
            }
            work[row_offset] = taui * sum;
        }

        correction = 0.0 + (0.0 * _Complex_I);
        for (row_offset = 0; row_offset < m; ++row_offset) {
            correction += a[(i + 1 + row_offset) + (i * lda)] * work[row_offset];
        }
        correction *= -0.5 * taui;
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

/* ZSYTRD - Reduce complex double symmetric matrix to tridiagonal form. */
LAPACK_KERNEL FBR_EXPORT void zsytrd_(char *uplo, int *n, double _Complex *a, int *lda,
    double _Complex *d, double _Complex *e, double _Complex *tau, double _Complex *work,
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
            work[0] = (double _Complex)((n_val > 0) ? (n_val * 32) : 1);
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
        fb_zsytrd_reduce_upper(n_val, a, lda_val, d, e, tau, work);
    } else {
        fb_zsytrd_reduce_lower(n_val, a, lda_val, d, e, tau, work);
    }
}
