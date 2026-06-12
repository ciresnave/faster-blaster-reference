#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

static int zhbtrf_is_upper(char uplo) {
    return uplo == 'U' || uplo == 'u';
}

static int zhbtrf_is_lower(char uplo) {
    return uplo == 'L' || uplo == 'l';
}

static void zhbtrf_clear_band(double _Complex *ab, int ldab, int n) {
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < ldab; ++i) {
            ab[i + (j * ldab)] = 0.0;
        }
    }
}

static void zhbtrf_load_dense(int upper, int n, int kd, const double _Complex *ab, int ldab, double _Complex *dense) {
    for (int j = 0; j < n; ++j) {
        int i_start;
        int i_end;

        if (upper) {
            i_start = (j - kd > 0) ? (j - kd) : 0;
            i_end = j;
        } else {
            i_start = j;
            i_end = ((j + kd) < (n - 1)) ? (j + kd) : (n - 1);
        }

        for (int i = i_start; i <= i_end; ++i) {
            double _Complex value = upper ? ab[kd + i - j + (j * ldab)] : ab[i - j + (j * ldab)];
            dense[(i * n) + j] = value;
            dense[(j * n) + i] = conj(value);
        }
    }
}

static void zhbtrf_store_band(int upper, int n, int kd, double _Complex *ab, int ldab, const double _Complex *dense) {
    zhbtrf_clear_band(ab, ldab, n);

    for (int j = 0; j < n; ++j) {
        if (upper) {
            int i_start = (j - kd > 0) ? (j - kd) : 0;
            for (int i = i_start; i <= j; ++i) {
                ab[kd + i - j + (j * ldab)] = (i == j) ? creal(dense[(j * n) + j]) : conj(dense[(j * n) + i]);
            }
        } else {
            int i_end = ((j + kd) < (n - 1)) ? (j + kd) : (n - 1);
            for (int i = j; i <= i_end; ++i) {
                ab[i - j + (j * ldab)] = (i == j) ? creal(dense[(j * n) + j]) : dense[(i * n) + j];
            }
        }
    }
}

/* ZHBTRF - Factorize double complex Hermitian banded matrix. */
LAPACK_KERNEL FBR_EXPORT void zhbtrf_(char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, int *info) {
    double _Complex *dense;
    int upper;
    int n_val;
    int kd_val;
    int ldab_val;

    if (!info) {
        return;
    }

    *info = 0;

    if (!uplo || (!zhbtrf_is_upper(*uplo) && !zhbtrf_is_lower(*uplo))) {
        *info = -1;
        return;
    }
    if (!n) {
        *info = -2;
        return;
    }
    if (!kd) {
        *info = -3;
        return;
    }
    if (!ab) {
        *info = -4;
        return;
    }
    if (!ldab) {
        *info = -5;
        return;
    }

    n_val = *n;
    kd_val = *kd;
    ldab_val = *ldab;

    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (kd_val < 0) {
        *info = -3;
        return;
    }
    if (ldab_val < kd_val + 1) {
        *info = -5;
        return;
    }
    if (n_val == 0) {
        return;
    }

    upper = zhbtrf_is_upper(*uplo);
    dense = (double _Complex *)calloc((size_t)n_val * (size_t)n_val, sizeof(double _Complex));
    if (!dense) {
        *info = -1000;
        return;
    }

    zhbtrf_load_dense(upper, n_val, kd_val, ab, ldab_val, dense);

    for (int j = 0; j < n_val; ++j) {
        double diag = creal(dense[(j * n_val) + j]);

        for (int k = 0; k < j; ++k) {
            double _Complex value = dense[(j * n_val) + k];
            diag -= creal(value * conj(value));
        }

        if (diag <= 0.0) {
            *info = j + 1;
            free(dense);
            return;
        }

        dense[(j * n_val) + j] = sqrt(diag);

        for (int i = j + 1; i < n_val; ++i) {
            double _Complex value = dense[(i * n_val) + j];

            for (int k = 0; k < j; ++k) {
                value -= dense[(i * n_val) + k] * conj(dense[(j * n_val) + k]);
            }

            dense[(i * n_val) + j] = value / creal(dense[(j * n_val) + j]);
        }
    }

    zhbtrf_store_band(upper, n_val, kd_val, ab, ldab_val, dense);
    free(dense);
}
