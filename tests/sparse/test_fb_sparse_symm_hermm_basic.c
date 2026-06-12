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

static void ref_s_symm(const float *a, const float *b, int n, int n_cols, float alpha, float beta, const float *c_in,
                       float *c_out, int ldB, int ldC) {
    for (int col = 0; col < n_cols; ++col) {
        for (int row = 0; row < n; ++row) {
            float dot = 0.0f;
            for (int k = 0; k < n; ++k) {
                dot += a[row + (k * n)] * b[k + (col * ldB)];
            }
            c_out[row + (col * ldC)] = (beta * c_in[row + (col * ldC)]) + (alpha * dot);
        }
    }
}

static void ref_z_hermm(const double _Complex *a, const double _Complex *b, int n, int n_cols, double _Complex alpha,
                        double _Complex beta, const double _Complex *c_in, double _Complex *c_out, int ldB, int ldC) {
    for (int col = 0; col < n_cols; ++col) {
        for (int row = 0; row < n; ++row) {
            double _Complex dot = 0.0;
            for (int k = 0; k < n; ++k) {
                dot += a[row + (k * n)] * b[k + (col * ldB)];
            }
            c_out[row + (col * ldC)] = (beta * c_in[row + (col * ldC)]) + (alpha * dot);
        }
    }
}

static fb_sparse_mat_t *make_sparse_s_symm(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    float values[3] = {2.0f, 1.0f, 3.0f};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_s_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_d_nonsquare(void) {
    int row_ind[3] = {0, 0, 1};
    int col_ind[3] = {0, 2, 1};
    double values[3] = {1.0, 2.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_d_create_coo(&mat, 2, 3, 3, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_z_hermm(void) {
    int row_ind[3] = {0, 0, 1};
    int col_ind[3] = {0, 1, 1};
    double _Complex values[3] = {
        MAKE_CDOUBLE(2.0, 0.0),
        MAKE_CDOUBLE(1.0, 1.0),
        MAKE_CDOUBLE(3.0, 0.0),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_z_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_c_hermm(void) {
    int row_ind[3] = {0, 0, 1};
    int col_ind[3] = {0, 1, 1};
    float _Complex values[3] = {
        MAKE_CFLOAT(2.0f, 0.0f),
        MAKE_CFLOAT(1.0f, 1.0f),
        MAKE_CFLOAT(3.0f, 0.0f),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_c_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_s_symm_values_and_invalid_ld(void) {
    const float dense_a[4] = {2.0f, 1.0f, 1.0f, 3.0f};
    float b[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float c_initial[4] = {1.0f, -1.0f, -1.0f, 2.0f};
    float expected[4] = {0.0f};
    float actual[4] = {0.0f};
    float alpha = 1.5f;
    float beta = 0.25f;
    fb_sparse_mat_t *a = make_sparse_s_symm();
    ASSERT_TRUE(a != NULL, "make_sparse_s_symm non-null");

    ref_s_symm(dense_a, b, 2, 2, alpha, beta, c_initial, expected, 2, 2);
    memcpy(actual, c_initial, sizeof(actual));

    fb_status_t st = fb_sparse_s_symm(a, FB_SPARSE_FILL_LOWER, 2, alpha, b, 2, beta, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_symm values status");
    assert_float_matrix_close(actual, expected, 2, 2, 2, 1e-5f, "s_symm values");

    memcpy(actual, c_initial, sizeof(actual));
    st = fb_sparse_s_symm(a, FB_SPARSE_FILL_LOWER, 2, alpha, b, 1, beta, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "s_symm invalid ldB");
    assert_float_matrix_close(actual, c_initial, 2, 2, 2, 1e-6f, "s_symm unchanged on invalid ldB");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_d_symm_nonsquare_rejected(void) {
    fb_sparse_mat_t *a = make_sparse_d_nonsquare();
    double b[2] = {1.0, 2.0};
    double actual[2] = {3.0, 4.0};
    ASSERT_TRUE(a != NULL, "make_sparse_d_nonsquare non-null");

    fb_status_t st = fb_sparse_d_symm(a, FB_SPARSE_FILL_UPPER, 1, 1.0, b, 2, 0.5, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "d_symm nonsquare rejected");
    ASSERT_EQ_DBL(actual[0], 3.0, 1e-12, "d_symm unchanged[0]");
    ASSERT_EQ_DBL(actual[1], 4.0, 1e-12, "d_symm unchanged[1]");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_z_hermm_generic_values(void) {
    const double _Complex dense_a[4] = {
        MAKE_CDOUBLE(2.0, 0.0),
        MAKE_CDOUBLE(1.0, -1.0),
        MAKE_CDOUBLE(1.0, 1.0),
        MAKE_CDOUBLE(3.0, 0.0),
    };
    double _Complex b[4] = {
        MAKE_CDOUBLE(1.0, 1.0),
        MAKE_CDOUBLE(2.0, 0.0),
        MAKE_CDOUBLE(0.0, 0.0),
        MAKE_CDOUBLE(-1.0, 1.0),
    };
    double _Complex c_initial[4] = {
        MAKE_CDOUBLE(1.0, 0.0),
        MAKE_CDOUBLE(0.5, -0.25),
        MAKE_CDOUBLE(-1.0, 1.0),
        MAKE_CDOUBLE(2.0, 1.0),
    };
    double _Complex expected[4] = {0.0};
    double _Complex actual[4] = {0.0};
    double _Complex alpha = MAKE_CDOUBLE(0.5, -0.25);
    double _Complex beta = MAKE_CDOUBLE(0.25, 0.5);
    fb_sparse_mat_t *a = make_sparse_z_hermm();
    ASSERT_TRUE(a != NULL, "make_sparse_z_hermm non-null");

    ref_z_hermm(dense_a, b, 2, 2, alpha, beta, c_initial, expected, 2, 2);
    memcpy(actual, c_initial, sizeof(actual));

    fb_status_t st = fb_sparse_hermm(a, FB_SPARSE_FILL_UPPER, 2, &alpha, b, 2, &beta, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "generic z_hermm status");
    assert_cdouble_matrix_close(actual, expected, 2, 2, 2, 1e-12, "generic z_hermm values");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_c_hermm_invalid_ldc(void) {
    fb_sparse_mat_t *a = make_sparse_c_hermm();
    float _Complex b[4] = {
        MAKE_CFLOAT(1.0f, 0.0f),
        MAKE_CFLOAT(0.0f, 1.0f),
        MAKE_CFLOAT(2.0f, -1.0f),
        MAKE_CFLOAT(1.0f, 1.0f),
    };
    float _Complex actual[4] = {
        MAKE_CFLOAT(3.0f, 0.0f),
        MAKE_CFLOAT(1.0f, -1.0f),
        MAKE_CFLOAT(-1.0f, 2.0f),
        MAKE_CFLOAT(4.0f, 0.5f),
    };
    float _Complex original[4] = {
        MAKE_CFLOAT(3.0f, 0.0f),
        MAKE_CFLOAT(1.0f, -1.0f),
        MAKE_CFLOAT(-1.0f, 2.0f),
        MAKE_CFLOAT(4.0f, 0.5f),
    };
    ASSERT_TRUE(a != NULL, "make_sparse_c_hermm non-null");

    fb_status_t st = fb_sparse_c_hermm(a, FB_SPARSE_FILL_LOWER, 2, MAKE_CFLOAT(1.0f, 0.0f), b, 2,
                                       MAKE_CFLOAT(0.5f, 0.0f), actual, 1);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "c_hermm invalid ldC");
    ASSERT_EQ_FLT(crealf(actual[0]), crealf(original[0]), 1e-6f, "c_hermm unchanged[0].real");
    ASSERT_EQ_FLT(cimagf(actual[0]), cimagf(original[0]), 1e-6f, "c_hermm unchanged[0].imag");
    ASSERT_EQ_FLT(crealf(actual[3]), crealf(original[3]), 1e-6f, "c_hermm unchanged[3].real");
    ASSERT_EQ_FLT(cimagf(actual[3]), cimagf(original[3]), 1e-6f, "c_hermm unchanged[3].imag");

    fb_sparse_destroy(a);
}

int main(void) {
    printf("=== sparse symm/hermm tests ===\n");
    test_fb_sparse_s_symm_values_and_invalid_ld();
    test_fb_sparse_d_symm_nonsquare_rejected();
    test_fb_sparse_z_hermm_generic_values();
    test_fb_sparse_c_hermm_invalid_ldc();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}