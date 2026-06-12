#include <stdint.h>

#include <blas_reference.h>

#include <math.h>

extern void xerbla_(char *srname, int *info);
extern float slamch_(char *cmach);

static int clatrs_lsame(char lhs, char rhs) {
    if (lhs >= 'a' && lhs <= 'z') {
        lhs = (char)(lhs - ('a' - 'A'));
    }
    if (rhs >= 'a' && rhs <= 'z') {
        rhs = (char)(rhs - ('a' - 'A'));
    }
    return lhs == rhs;
}

static float clatrs_abs1(float _Complex value) {
    return fabsf(crealf(value)) + fabsf(cimagf(value));
}

static float _Complex clatrs_triangular_entry(const float _Complex *a, int lda, int upper, int unit_diag, int row,
                                              int col) {
    if (row == col) {
        return unit_diag ? (float _Complex)1.0F : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : (float _Complex)0.0F;
    }

    return (row > col) ? a[row + (col * lda)] : (float _Complex)0.0F;
}

static float _Complex clatrs_operator_entry(const float _Complex *a, int lda, int upper, int unit_diag, char trans,
                                            int row, int col) {
    float _Complex value;

    if (clatrs_lsame(trans, 'N')) {
        return clatrs_triangular_entry(a, lda, upper, unit_diag, row, col);
    }

    value = clatrs_triangular_entry(a, lda, upper, unit_diag, col, row);
    if (clatrs_lsame(trans, 'C')) {
        value = conjf(value);
    }

    return value;
}

static void clatrs_compute_cnorm(char uplo, int n, const float _Complex *a, int lda, float *cnorm) {
    int upper = clatrs_lsame(uplo, 'U');

    for (int col = 0; col < n; ++col) {
        float sum = 0.0F;

        if (upper) {
            for (int row = 0; row < col; ++row) {
                sum += clatrs_abs1(a[row + (col * lda)]);
            }
        } else {
            for (int row = col + 1; row < n; ++row) {
                sum += clatrs_abs1(a[row + (col * lda)]);
            }
        }

        cnorm[col] = sum;
    }
}

static float clatrs_max_abs1(int n, const float _Complex *x) {
    float max_value = 0.0F;

    for (int i = 0; i < n; ++i) {
        float magnitude = clatrs_abs1(x[i]);

        if (magnitude > max_value) {
            max_value = magnitude;
        }
    }

    return max_value;
}

static void clatrs_scale_vector(int n, float factor, float _Complex *x) {
    if (factor == 1.0F) {
        return;
    }

    for (int i = 0; i < n; ++i) {
        x[i] *= factor;
    }
}

LAPACK_AUX FBR_EXPORT void clatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *a,
                                   int *lda, float _Complex *x, float *scale, float *cnorm, int *info) {
    char precision_code = 'P';
    char safe_minimum_code = 'S';
    int n_val;
    int lda_val;
    int upper;
    int unit_diag;
    int solve_upper;
    float precision;
    float smlnum;
    float bignum;

    if (!uplo || !trans || !diag || !normin || !n || !a || !lda || !x || !scale || !cnorm || !info) {
        return;
    }

    n_val = *n;
    lda_val = *lda;
    upper = clatrs_lsame(*uplo, 'U');
    unit_diag = clatrs_lsame(*diag, 'U');

    *info = 0;
    *scale = 1.0F;

    if (!upper && !clatrs_lsame(*uplo, 'L')) {
        *info = -1;
    } else if (!clatrs_lsame(*trans, 'N') && !clatrs_lsame(*trans, 'T') && !clatrs_lsame(*trans, 'C')) {
        *info = -2;
    } else if (!unit_diag && !clatrs_lsame(*diag, 'N')) {
        *info = -3;
    } else if (!clatrs_lsame(*normin, 'N') && !clatrs_lsame(*normin, 'Y')) {
        *info = -4;
    } else if (n_val < 0) {
        *info = -5;
    } else if (lda_val < ((n_val > 0) ? n_val : 1)) {
        *info = -7;
    }

    if (*info != 0) {
        int parameter = -*info;

        xerbla_("CLATRS", &parameter);
        return;
    }

    if (n_val == 0) {
        return;
    }

    if (clatrs_lsame(*normin, 'N')) {
        clatrs_compute_cnorm(*uplo, n_val, a, lda_val, cnorm);
    }

    precision = slamch_(&precision_code);
    if (precision == 0.0F) {
        precision = 1.0F;
    }
    smlnum = slamch_(&safe_minimum_code) / precision;
    bignum = 1.0F / smlnum;
    solve_upper = clatrs_lsame(*trans, 'N') ? upper : !upper;

    for (int row = solve_upper ? (n_val - 1) : 0; solve_upper ? (row >= 0) : (row < n_val);
         row += solve_upper ? -1 : 1) {
        float max_before = clatrs_max_abs1(n_val, x);
        float row_bound = cnorm[row] + 1.0F;

        if (max_before > 0.0F && row_bound > 0.0F && max_before > bignum / row_bound) {
            float factor = (0.5F * bignum) / (max_before * row_bound);

            if (factor < 1.0F) {
                clatrs_scale_vector(n_val, factor, x);
                *scale *= factor;
            }
        }

        float _Complex rhs = x[row];

        if (solve_upper) {
            for (int col = row + 1; col < n_val; ++col) {
                rhs -= clatrs_operator_entry(a, lda_val, upper, unit_diag, *trans, row, col) * x[col];
            }
        } else {
            for (int col = 0; col < row; ++col) {
                rhs -= clatrs_operator_entry(a, lda_val, upper, unit_diag, *trans, row, col) * x[col];
            }
        }

        if (!unit_diag) {
            float _Complex diagonal = clatrs_operator_entry(a, lda_val, upper, 0, *trans, row, row);
            float diagonal_abs = clatrs_abs1(diagonal);
            float rhs_abs = clatrs_abs1(rhs);

            if (diagonal_abs == 0.0F) {
                for (int i = 0; i < n_val; ++i) {
                    x[i] = (float _Complex)0.0F;
                }
                x[row] = (float _Complex)1.0F;
                *scale = 0.0F;
                return;
            }

            if (rhs_abs > 0.0F && diagonal_abs < 1.0F && rhs_abs > diagonal_abs * bignum) {
                float factor = (0.5F * diagonal_abs * bignum) / rhs_abs;

                if (factor < 1.0F) {
                    clatrs_scale_vector(n_val, factor, x);
                    rhs *= factor;
                    *scale *= factor;
                }
            }

            rhs /= diagonal;
        }

        if (clatrs_abs1(rhs) > bignum) {
            float factor = (0.5F * bignum) / clatrs_abs1(rhs);

            if (factor < 1.0F) {
                clatrs_scale_vector(n_val, factor, x);
                rhs *= factor;
                *scale *= factor;
            }
        }

        x[row] = rhs;
    }
}
