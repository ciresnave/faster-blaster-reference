#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

static int chbtrf_is_upper(char uplo) {
    return uplo == 'U' || uplo == 'u';
}

static int chbtrf_is_lower(char uplo) {
    return uplo == 'L' || uplo == 'l';
}

static void chbtrf_clear_band(float _Complex *ab, int ldab, int n) {
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < ldab; ++i) {
            ab[i + (j * ldab)] = 0.0F;
        }
    }
}

static void chbtrf_load_dense(int upper, int n, int kd, const float _Complex *ab, int ldab, float _Complex *dense) {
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
            float _Complex value = upper ? ab[kd + i - j + (j * ldab)] : ab[i - j + (j * ldab)];
            dense[(i * n) + j] = value;
            dense[(j * n) + i] = conjf(value);
        }
    }
}

static void chbtrf_store_band(int upper, int n, int kd, float _Complex *ab, int ldab, const float _Complex *dense) {
    chbtrf_clear_band(ab, ldab, n);

    for (int j = 0; j < n; ++j) {
        if (upper) {
            int i_start = (j - kd > 0) ? (j - kd) : 0;
            for (int i = i_start; i <= j; ++i) {
                ab[kd + i - j + (j * ldab)] = (i == j) ? crealf(dense[(j * n) + j]) : conjf(dense[(j * n) + i]);
            }
        } else {
            int i_end = ((j + kd) < (n - 1)) ? (j + kd) : (n - 1);
            for (int i = j; i <= i_end; ++i) {
                ab[i - j + (j * ldab)] = (i == j) ? crealf(dense[(j * n) + j]) : dense[(i * n) + j];
            }
        }
    }
}

/* CHBTRF - Factorize Hermitian banded matrix (complex single). */
LAPACK_KERNEL FBR_EXPORT void chbtrf_(char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, int *info) {
    float _Complex *dense;
    int upper;
    int n_val;
    int kd_val;
    int ldab_val;

    if (!info) {
        return;
    }

    *info = 0;

    if (!uplo || (!chbtrf_is_upper(*uplo) && !chbtrf_is_lower(*uplo))) {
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

    upper = chbtrf_is_upper(*uplo);
    dense = (float _Complex *)calloc((size_t)n_val * (size_t)n_val, sizeof(float _Complex));
    if (!dense) {
        *info = -1000;
        return;
    }

    chbtrf_load_dense(upper, n_val, kd_val, ab, ldab_val, dense);

    for (int j = 0; j < n_val; ++j) {
        float diag = crealf(dense[(j * n_val) + j]);

        for (int k = 0; k < j; ++k) {
            float _Complex value = dense[(j * n_val) + k];
            diag -= crealf(value * conjf(value));
        }

        if (diag <= 0.0F) {
            *info = j + 1;
            free(dense);
            return;
        }

        dense[(j * n_val) + j] = sqrtf(diag);

        for (int i = j + 1; i < n_val; ++i) {
            float _Complex value = dense[(i * n_val) + j];

            for (int k = 0; k < j; ++k) {
                value -= dense[(i * n_val) + k] * conjf(dense[(j * n_val) + k]);
            }

            dense[(i * n_val) + j] = value / crealf(dense[(j * n_val) + j]);
        }
    }

    chbtrf_store_band(upper, n_val, kd_val, ab, ldab_val, dense);
    free(dense);
}
