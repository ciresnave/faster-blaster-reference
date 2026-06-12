#include "complex_math_builtins.h"
#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>
#include <string.h>

#define MAKE_CFLOAT(r, i) (__builtin_complex((float)(r), (float)(i)))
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

static void ref_s_syr2k(const float *a, const float *b, int rows, int cols, float alpha, float beta, const float *c_in,
                        float *c_out, int ldC) {
    for (int col = 0; col < rows; ++col) {
        for (int row = 0; row <= col; ++row) {
            float dot_ab = 0.0f;
            float dot_ba = 0.0f;
            for (int k = 0; k < cols; ++k) {
                dot_ab += a[(row * cols) + k] * b[(col * cols) + k];
                dot_ba += b[(row * cols) + k] * a[(col * cols) + k];
            }
            float updated = (beta * c_in[row + (col * ldC)]) + (alpha * (dot_ab + dot_ba));
            c_out[row + (col * ldC)] = updated;
            if (row != col) {
                c_out[col + (row * ldC)] = updated;
            }
        }
    }
}

static void ref_z_syr2k(const double _Complex *a, const double _Complex *b, int rows, int cols, double _Complex alpha,
                        double _Complex beta, const double _Complex *c_in, double _Complex *c_out, int ldC) {
    for (int col = 0; col < rows; ++col) {
        for (int row = 0; row <= col; ++row) {
            double _Complex dot_ab = 0.0;
            double _Complex dot_ba = 0.0;
            for (int k = 0; k < cols; ++k) {
                dot_ab += a[(row * cols) + k] * b[(col * cols) + k];
                dot_ba += b[(row * cols) + k] * a[(col * cols) + k];
            }
            double _Complex updated = (beta * c_in[row + (col * ldC)]) + (alpha * (dot_ab + dot_ba));
            c_out[row + (col * ldC)] = updated;
            if (row != col) {
                c_out[col + (row * ldC)] = updated;
            }
        }
    }
}

static fb_sparse_mat_t *make_sparse_s_a(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 2, 1, 2};
    float values[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_s_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_s_b(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 1, 0, 2};
    float values[4] = {2.0f, -1.0f, 1.0f, 3.0f};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_s_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_d_bad_shape(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    double values[3] = {1.0, 2.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_d_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_d_b(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 1, 0, 2};
    double values[4] = {2.0, -1.0, 1.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_d_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_z_a(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 2, 1, 2};
    double _Complex values[4] = {
        MAKE_CDOUBLE(1.0, 1.0),
        MAKE_CDOUBLE(2.0, -1.0),
        MAKE_CDOUBLE(3.0, 2.0),
        MAKE_CDOUBLE(4.0, 1.0),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_z_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_z_b(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 1, 0, 2};
    double _Complex values[4] = {
        MAKE_CDOUBLE(2.0, 0.5),
        MAKE_CDOUBLE(-1.0, 1.0),
        MAKE_CDOUBLE(1.0, -2.0),
        MAKE_CDOUBLE(3.0, 0.0),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_z_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_s_syr2k_values_and_invalid_ldc(void) {
    const float dense_a[6] = {1.0f, 0.0f, 2.0f, 0.0f, 3.0f, 4.0f};
    const float dense_b[6] = {2.0f, -1.0f, 0.0f, 1.0f, 0.0f, 3.0f};
    float c_initial[4] = {1.0f, 0.5f, 0.5f, 2.0f};
    float expected[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float actual[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float alpha = 0.5f;
    float beta = 0.25f;
    fb_sparse_mat_t *a = make_sparse_s_a();
    fb_sparse_mat_t *b = make_sparse_s_b();
    ASSERT_TRUE(a != NULL, "make_sparse_s_a non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_s_b non-null");

    ref_s_syr2k(dense_a, dense_b, 2, 3, alpha, beta, c_initial, expected, 2);
    memcpy(actual, c_initial, sizeof(actual));

    fb_status_t st = fb_sparse_s_syr2k(a, b, FB_SPARSE_FILL_LOWER, alpha, beta, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_syr2k values status");
    assert_float_matrix_close(actual, expected, 2, 2, 2, 1e-5f, "s_syr2k values");

    memcpy(actual, c_initial, sizeof(actual));
    st = fb_sparse_s_syr2k(a, b, FB_SPARSE_FILL_LOWER, alpha, beta, actual, 1);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "s_syr2k invalid ldc");
    assert_float_matrix_close(actual, c_initial, 2, 2, 2, 1e-6f, "s_syr2k unchanged on invalid ldc");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

static void test_fb_sparse_d_syr2k_shape_mismatch(void) {
    fb_sparse_mat_t *a = NULL;
    fb_sparse_mat_t *b = make_sparse_d_bad_shape();
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 2, 1, 2};
    double values[4] = {1.0, 2.0, 3.0, 4.0};
    double c_initial[4] = {1.0, 0.0, 0.0, 1.0};
    double actual[4] = {1.0, 0.0, 0.0, 1.0};
    fb_status_t st = fb_sparse_d_create_coo(&a, 2, 3, 4, row_ind, col_ind, values);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "make_sparse_d_a status");
    ASSERT_TRUE(b != NULL, "make_sparse_d_bad_shape non-null");

    st = fb_sparse_d_syr2k(a, b, FB_SPARSE_FILL_UPPER, 1.0, 0.5, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "d_syr2k shape mismatch");
    ASSERT_EQ_DBL(actual[0], c_initial[0], 1e-12, "d_syr2k unchanged[0]");
    ASSERT_EQ_DBL(actual[3], c_initial[3], 1e-12, "d_syr2k unchanged[3]");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

static void test_fb_sparse_syr2k_generic_dtype_mismatch(void) {
    fb_sparse_mat_t *a = make_sparse_s_a();
    fb_sparse_mat_t *b = make_sparse_d_b();
    float alpha = 1.0f;
    float beta = 0.0f;
    float actual[4] = {3.0f, 1.0f, 1.0f, 4.0f};
    float original[4] = {3.0f, 1.0f, 1.0f, 4.0f};
    ASSERT_TRUE(a != NULL, "make_sparse_s_a for generic mismatch non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_d_b non-null");

    fb_status_t st = fb_sparse_syr2k(a, b, FB_SPARSE_FILL_LOWER, &alpha, &beta, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "generic syr2k dtype mismatch");
    assert_float_matrix_close(actual, original, 2, 2, 2, 1e-6f, "generic syr2k unchanged on mismatch");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

static void test_fb_sparse_z_syr2k_generic_values(void) {
    const double _Complex dense_a[6] = {
        MAKE_CDOUBLE(1.0, 1.0), MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(2.0, -1.0),
        MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(3.0, 2.0), MAKE_CDOUBLE(4.0, 1.0),
    };
    const double _Complex dense_b[6] = {
        MAKE_CDOUBLE(2.0, 0.5),  MAKE_CDOUBLE(-1.0, 1.0), MAKE_CDOUBLE(0.0, 0.0),
        MAKE_CDOUBLE(1.0, -2.0), MAKE_CDOUBLE(0.0, 0.0),  MAKE_CDOUBLE(3.0, 0.0),
    };
    double _Complex c_initial[4] = {
        MAKE_CDOUBLE(1.0, 0.0),
        MAKE_CDOUBLE(0.5, -0.25),
        MAKE_CDOUBLE(0.5, -0.25),
        MAKE_CDOUBLE(2.0, 1.0),
    };
    double _Complex expected[4] = {0.0};
    double _Complex actual[4] = {0.0};
    double _Complex alpha = MAKE_CDOUBLE(0.5, -0.25);
    double _Complex beta = MAKE_CDOUBLE(0.25, 0.5);
    fb_sparse_mat_t *a = make_sparse_z_a();
    fb_sparse_mat_t *b = make_sparse_z_b();
    ASSERT_TRUE(a != NULL, "make_sparse_z_a non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_z_b non-null");

    ref_z_syr2k(dense_a, dense_b, 2, 3, alpha, beta, c_initial, expected, 2);
    memcpy(actual, c_initial, sizeof(actual));

    fb_status_t st = fb_sparse_syr2k(a, b, FB_SPARSE_FILL_UPPER, &alpha, &beta, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "generic z_syr2k status");
    assert_cdouble_matrix_close(actual, expected, 2, 2, 2, 1e-12, "generic z_syr2k values");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

int main(void) {
    printf("=== sparse syr2k tests ===\n");
    test_fb_sparse_s_syr2k_values_and_invalid_ldc();
    test_fb_sparse_d_syr2k_shape_mismatch();
    test_fb_sparse_syr2k_generic_dtype_mismatch();
    test_fb_sparse_z_syr2k_generic_values();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}