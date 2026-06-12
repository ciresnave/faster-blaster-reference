#include "complex_math_builtins.h"
#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>
#include <string.h>

#define MAKE_CDOUBLE(r, i) (__builtin_complex((double)(r), (double)(i)))

static void assert_float_matrix_close(const float *actual, const float *expected, int rows, int cols, int ld, float tol,
                                      const char *name) {
    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            char label[128];
            snprintf(label, sizeof(label), "%s[%d,%d]", name, row, col);
            ASSERT_EQ_FLT(actual[row + (col * ld)], expected[row + (col * ld)], tol, label);
        }
    }
}

static void assert_cdouble_matrix_close(const double _Complex *actual, const double _Complex *expected, int rows,
                                        int cols, int ld, double tol, const char *name) {
    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            char label_real[128];
            char label_imag[128];
            snprintf(label_real, sizeof(label_real), "%s[%d,%d].real", name, row, col);
            snprintf(label_imag, sizeof(label_imag), "%s[%d,%d].imag", name, row, col);
            ASSERT_EQ_DBL(creal(actual[row + (col * ld)]), creal(expected[row + (col * ld)]), tol, label_real);
            ASSERT_EQ_DBL(cimag(actual[row + (col * ld)]), cimag(expected[row + (col * ld)]), tol, label_imag);
        }
    }
}

static void ref_s_trsm_lower(const float *a, int n, int n_cols, fb_sparse_diag_type_t diag, float alpha, const float *b,
                             int ldB, float *x, int ldX) {
    for (int col = 0; col < n_cols; ++col) {
        for (int row = 0; row < n; ++row) {
            float acc = alpha * b[row + (col * ldB)];
            for (int k = 0; k < row; ++k) {
                acc -= a[row + (k * n)] * x[k + (col * ldX)];
            }
            if (diag == FB_SPARSE_DIAG_NON_UNIT) {
                acc /= a[row + (row * n)];
            }
            x[row + (col * ldX)] = acc;
        }
    }
}

static void ref_z_trsm_lower_conj_transpose(const double _Complex *a, int n, int n_cols, fb_sparse_diag_type_t diag,
                                            double _Complex alpha, const double _Complex *b, int ldB,
                                            double _Complex *x, int ldX) {
    for (int col = 0; col < n_cols; ++col) {
        for (int row = n - 1; row >= 0; --row) {
            double _Complex acc = alpha * b[row + (col * ldB)];
            for (int k = row + 1; k < n; ++k) {
                acc -= conj(a[k + (row * n)]) * x[k + (col * ldX)];
            }
            if (diag == FB_SPARSE_DIAG_NON_UNIT) {
                acc /= conj(a[row + (row * n)]);
            }
            x[row + (col * ldX)] = acc;
        }
    }
}

static fb_sparse_mat_t *make_sparse_s_lower_trsm(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    float values[3] = {2.0f, 1.0f, 3.0f};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_s_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_d_nonsquare_trsm(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    double values[3] = {2.0, 1.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_d_create_coo(&mat, 2, 3, 3, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_z_lower_trsm(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    double _Complex values[3] = {
        MAKE_CDOUBLE(2.0, 1.0),
        MAKE_CDOUBLE(1.0, -2.0),
        MAKE_CDOUBLE(3.0, -1.0),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_z_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_s_trsm_values_and_invalid_lds(void) {
    const float dense_a[4] = {2.0f, 1.0f, 0.0f, 3.0f};
    float b[4] = {1.0f, 7.0f, 2.0f, 11.0f};
    float expected[4] = {0.0f};
    float actual[4] = {-1.0f, -1.0f, -1.0f, -1.0f};
    float original[4] = {9.0f, 8.0f, 7.0f, 6.0f};
    float alpha = 2.0f;
    fb_sparse_mat_t *a = make_sparse_s_lower_trsm();
    ASSERT_TRUE(a != NULL, "make_sparse_s_lower_trsm non-null");

    ref_s_trsm_lower(dense_a, 2, 2, FB_SPARSE_DIAG_NON_UNIT, alpha, b, 2, expected, 2);
    memset(actual, 0, sizeof(actual));

    fb_status_t st = fb_sparse_s_trsm(a, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 2,
                                      alpha, b, 2, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_trsm values status");
    assert_float_matrix_close(actual, expected, 2, 2, 2, 1e-5f, "s_trsm values");

    memcpy(actual, original, sizeof(actual));
    st = fb_sparse_s_trsm(a, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 2, alpha, b, 1,
                          actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "s_trsm invalid ldB");
    assert_float_matrix_close(actual, original, 2, 2, 2, 1e-6f, "s_trsm unchanged on invalid ldB");

    memcpy(actual, original, sizeof(actual));
    st = fb_sparse_s_trsm(a, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 2, alpha, b, 2,
                          actual, 1);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "s_trsm invalid ldX");
    assert_float_matrix_close(actual, original, 2, 2, 2, 1e-6f, "s_trsm unchanged on invalid ldX");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_d_trsm_nonsquare_rejected(void) {
    fb_sparse_mat_t *a = make_sparse_d_nonsquare_trsm();
    double b[2] = {1.0, 2.0};
    double actual[2] = {4.0, -3.0};
    ASSERT_TRUE(a != NULL, "make_sparse_d_nonsquare_trsm non-null");

    fb_status_t st = fb_sparse_d_trsm(a, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1, 1.0,
                                      b, 2, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "d_trsm nonsquare rejected");
    ASSERT_EQ_DBL(actual[0], 4.0, 1e-12, "d_trsm unchanged[0]");
    ASSERT_EQ_DBL(actual[1], -3.0, 1e-12, "d_trsm unchanged[1]");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_z_trsm_generic_conj_transpose_values(void) {
    const double _Complex dense_a[4] = {
        MAKE_CDOUBLE(2.0, 1.0),
        MAKE_CDOUBLE(1.0, -2.0),
        MAKE_CDOUBLE(0.0, 0.0),
        MAKE_CDOUBLE(3.0, -1.0),
    };
    double _Complex b[4] = {
        MAKE_CDOUBLE(1.0, 1.0),
        MAKE_CDOUBLE(2.0, -1.0),
        MAKE_CDOUBLE(-1.0, 0.5),
        MAKE_CDOUBLE(0.25, 1.5),
    };
    double _Complex expected[4] = {0.0};
    double _Complex actual[4] = {0.0};
    double _Complex alpha = MAKE_CDOUBLE(1.0, -0.5);
    fb_sparse_mat_t *a = make_sparse_z_lower_trsm();
    ASSERT_TRUE(a != NULL, "make_sparse_z_lower_trsm non-null");

    ref_z_trsm_lower_conj_transpose(dense_a, 2, 2, FB_SPARSE_DIAG_NON_UNIT, alpha, b, 2, expected, 2);

    fb_status_t st = fb_sparse_trsm(a, FB_SPARSE_CONJUGATE_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 2,
                                    &alpha, b, 2, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "generic z_trsm conj-transpose status");
    assert_cdouble_matrix_close(actual, expected, 2, 2, 2, 1e-12, "generic z_trsm conj-transpose");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_trsm_generic_null_alpha(void) {
    fb_sparse_mat_t *a = make_sparse_s_lower_trsm();
    float b[2] = {1.0f, 7.0f};
    float actual[2] = {5.0f, -4.0f};
    float original[2] = {5.0f, -4.0f};
    ASSERT_TRUE(a != NULL, "make_sparse_s_lower_trsm for generic null alpha non-null");

    fb_status_t st = fb_sparse_trsm(a, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1, NULL,
                                    b, 2, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "generic trsm null alpha");
    ASSERT_EQ_FLT(actual[0], original[0], 1e-6f, "generic trsm unchanged[0]");
    ASSERT_EQ_FLT(actual[1], original[1], 1e-6f, "generic trsm unchanged[1]");

    fb_sparse_destroy(a);
}

int main(void) {
    printf("=== sparse trsm tests ===\n");
    test_fb_sparse_s_trsm_values_and_invalid_lds();
    test_fb_sparse_d_trsm_nonsquare_rejected();
    test_fb_sparse_z_trsm_generic_conj_transpose_values();
    test_fb_sparse_trsm_generic_null_alpha();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}