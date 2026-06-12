#include <blas_reference.h>

static char lascl_upper(char type) {
    if (type >= 'a' && type <= 'z') {
        return (char)(type - ('a' - 'A'));
    }

    return type;
}

static int lascl_real_validate(char type, int kl, int m, int n, int lda, int *info) {
    int min_lda = 1;

    *info = 0;

    if (type != 'G' && type != 'L' && type != 'U' && type != 'H' && type != 'B' && type != 'Q') {
        *info = -1;
        return 0;
    }

    if (kl < 0) {
        *info = -2;
        return 0;
    }

    if (m < 0) {
        *info = -6;
        return 0;
    }

    if (n < 0) {
        *info = -7;
        return 0;
    }

    if (type == 'B' || type == 'Q') {
        min_lda = kl + 1;
    } else if (m > 1) {
        min_lda = m;
    }

    if (lda < min_lda) {
        *info = -9;
        return 0;
    }

    return 1;
}

static void slascl_apply(char type, int kl, int m, int n, float scale, float *a, int lda) {
    if (type == 'G') {
        for (int j = 0; j < n; ++j) {
            for (int i = 0; i < m; ++i) {
                a[i + (j * lda)] *= scale;
            }
        }
    } else if (type == 'L') {
        for (int j = 0; j < n; ++j) {
            for (int i = j; i < m; ++i) {
                a[i + (j * lda)] *= scale;
            }
        }
    } else if (type == 'U') {
        for (int j = 0; j < n; ++j) {
            int i_end = (j < (m - 1)) ? j : (m - 1);
            for (int i = 0; i <= i_end; ++i) {
                a[i + (j * lda)] *= scale;
            }
        }
    } else if (type == 'H') {
        for (int j = 0; j < n; ++j) {
            int i_end = (j + 1 < m) ? (j + 1) : (m - 1);
            for (int i = 0; i <= i_end; ++i) {
                a[i + (j * lda)] *= scale;
            }
        }
    } else if (type == 'B') {
        for (int j = 0; j < n; ++j) {
            int row_end = kl;
            if (m - 1 - j < row_end) {
                row_end = m - 1 - j;
            }

            for (int row = 0; row <= row_end; ++row) {
                a[row + (j * lda)] *= scale;
            }
        }
    } else if (type == 'Q') {
        for (int j = 0; j < n; ++j) {
            int row_start = kl - j;
            if (row_start < 0) {
                row_start = 0;
            }

            for (int row = row_start; row <= kl; ++row) {
                a[row + (j * lda)] *= scale;
            }
        }
    }
}

static void dlascl_apply(char type, int kl, int m, int n, double scale, double *a, int lda) {
    if (type == 'G') {
        for (int j = 0; j < n; ++j) {
            for (int i = 0; i < m; ++i) {
                a[i + (j * lda)] *= scale;
            }
        }
    } else if (type == 'L') {
        for (int j = 0; j < n; ++j) {
            for (int i = j; i < m; ++i) {
                a[i + (j * lda)] *= scale;
            }
        }
    } else if (type == 'U') {
        for (int j = 0; j < n; ++j) {
            int i_end = (j < (m - 1)) ? j : (m - 1);
            for (int i = 0; i <= i_end; ++i) {
                a[i + (j * lda)] *= scale;
            }
        }
    } else if (type == 'H') {
        for (int j = 0; j < n; ++j) {
            int i_end = (j + 1 < m) ? (j + 1) : (m - 1);
            for (int i = 0; i <= i_end; ++i) {
                a[i + (j * lda)] *= scale;
            }
        }
    } else if (type == 'B') {
        for (int j = 0; j < n; ++j) {
            int row_end = kl;
            if (m - 1 - j < row_end) {
                row_end = m - 1 - j;
            }

            for (int row = 0; row <= row_end; ++row) {
                a[row + (j * lda)] *= scale;
            }
        }
    } else if (type == 'Q') {
        for (int j = 0; j < n; ++j) {
            int row_start = kl - j;
            if (row_start < 0) {
                row_start = 0;
            }

            for (int row = row_start; row <= kl; ++row) {
                a[row + (j * lda)] *= scale;
            }
        }
    }
}

LAPACK_AUX FBR_EXPORT void slascl_(const char *type, const int *kl, const int *ku, const float *cfrom, const float *cto,
                                   const int *m, const int *n, float *a, const int *lda, int *info) {
    char matrix_type = lascl_upper(type[0]);
    int kl_value = *kl;
    int ku_value = *ku;
    int m_value = *m;
    int n_value = *n;
    int lda_value = *lda;

    (void)ku_value;

    if (!lascl_real_validate(matrix_type, kl_value, m_value, n_value, lda_value, info)) {
        return;
    }

    if (*cfrom == 0.0F) {
        *info = -4;
        return;
    }

    if (m_value == 0 || n_value == 0 || *cfrom == *cto) {
        return;
    }

    slascl_apply(matrix_type, kl_value, m_value, n_value, (*cto / *cfrom), a, lda_value);
}

LAPACK_AUX FBR_EXPORT void dlascl_(const char *type, const int *kl, const int *ku, const double *cfrom,
                                   const double *cto, const int *m, const int *n, double *a, const int *lda,
                                   int *info) {
    char matrix_type = lascl_upper(type[0]);
    int kl_value = *kl;
    int ku_value = *ku;
    int m_value = *m;
    int n_value = *n;
    int lda_value = *lda;

    (void)ku_value;

    if (!lascl_real_validate(matrix_type, kl_value, m_value, n_value, lda_value, info)) {
        return;
    }

    if (*cfrom == 0.0) {
        *info = -4;
        return;
    }

    if (m_value == 0 || n_value == 0 || *cfrom == *cto) {
        return;
    }

    dlascl_apply(matrix_type, kl_value, m_value, n_value, (*cto / *cfrom), a, lda_value);
}
