#include "complex_math_builtins.h"
#include "fb_sparse.h"
#include "test_common.h"


#include <stdio.h>
#include <stdlib.h>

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

static void assert_double_matrix_close(const double *actual, const double *expected, int rows, int cols, int ld,
                                       double tol, const char *name) {
    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            char label[128];
            snprintf(label, sizeof(label), "%s[%d,%d]", name, row, col);
            ASSERT_EQ_DBL(actual[row + (col * ld)], expected[row + (col * ld)], tol, label);
        }
    }
}

static void assert_cfloat_matrix_close(const float _Complex *actual, const float _Complex *expected, int rows, int cols,
                                       int ld, float tol, const char *name) {
    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            char label_real[128];
            char label_imag[128];
            snprintf(label_real, sizeof(label_real), "%s[%d,%d].real", name, row, col);
            snprintf(label_imag, sizeof(label_imag), "%s[%d,%d].imag", name, row, col);
            ASSERT_EQ_FLT(crealf(actual[row + (col * ld)]), crealf(expected[row + (col * ld)]), tol, label_real);
            ASSERT_EQ_FLT(cimagf(actual[row + (col * ld)]), cimagf(expected[row + (col * ld)]), tol, label_imag);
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

static void ref_s_syrk(const float *a, int rows, int cols, fb_sparse_operation_t op, float alpha, float beta,
                       const float *c_in, float *c_out, int ld) {
    int n = (op == FB_SPARSE_NON_TRANSPOSE) ? rows : cols;
    int inner = (op == FB_SPARSE_NON_TRANSPOSE) ? cols : rows;
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row <= col; ++row) {
            float dot = 0.0f;
            for (int k = 0; k < inner; ++k) {
                float lhs = (op == FB_SPARSE_NON_TRANSPOSE) ? a[(row * cols) + k] : a[(k * cols) + row];
                float rhs = (op == FB_SPARSE_NON_TRANSPOSE) ? a[(col * cols) + k] : a[(k * cols) + col];
                dot += lhs * rhs;
            }
            float updated = (beta * c_in[row + (col * ld)]) + (alpha * dot);
            c_out[row + (col * ld)] = updated;
            if (row != col) {
                c_out[col + (row * ld)] = updated;
            }
        }
    }
}

static void ref_d_syrk(const double *a, int rows, int cols, fb_sparse_operation_t op, double alpha, double beta,
                       const double *c_in, double *c_out, int ld) {
    int n = (op == FB_SPARSE_NON_TRANSPOSE) ? rows : cols;
    int inner = (op == FB_SPARSE_NON_TRANSPOSE) ? cols : rows;
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row <= col; ++row) {
            double dot = 0.0;
            for (int k = 0; k < inner; ++k) {
                double lhs = (op == FB_SPARSE_NON_TRANSPOSE) ? a[(row * cols) + k] : a[(k * cols) + row];
                double rhs = (op == FB_SPARSE_NON_TRANSPOSE) ? a[(col * cols) + k] : a[(k * cols) + col];
                dot += lhs * rhs;
            }
            double updated = (beta * c_in[row + (col * ld)]) + (alpha * dot);
            c_out[row + (col * ld)] = updated;
            if (row != col) {
                c_out[col + (row * ld)] = updated;
            }
        }
    }
}

static void ref_c_syrk(const float _Complex *a, int rows, int cols, fb_sparse_operation_t op, float _Complex alpha,
                       float _Complex beta, const float _Complex *c_in, float _Complex *c_out, int ld) {
    int n = (op == FB_SPARSE_NON_TRANSPOSE) ? rows : cols;
    int inner = (op == FB_SPARSE_NON_TRANSPOSE) ? cols : rows;
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row <= col; ++row) {
            float _Complex dot = 0.0f;
            for (int k = 0; k < inner; ++k) {
                float _Complex lhs = (op == FB_SPARSE_NON_TRANSPOSE) ? a[(row * cols) + k] : a[(k * cols) + row];
                float _Complex rhs = (op == FB_SPARSE_NON_TRANSPOSE) ? a[(col * cols) + k] : a[(k * cols) + col];
                dot += lhs * rhs;
            }
            float _Complex updated = (beta * c_in[row + (col * ld)]) + (alpha * dot);
            c_out[row + (col * ld)] = updated;
            if (row != col) {
                c_out[col + (row * ld)] = updated;
            }
        }
    }
}

static fb_sparse_mat_t *make_sparse_s_matrix(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 2, 1, 2};
    float values[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_s_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);
    if (st != FB_STATUS_SUCCESS) {
        return NULL;
    }
    return mat;
}

static fb_sparse_mat_t *make_sparse_d_matrix(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 2, 1, 2};
    double values[4] = {1.0, 2.0, 3.0, 4.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_d_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);
    if (st != FB_STATUS_SUCCESS) {
        return NULL;
    }
    return mat;
}

static fb_sparse_mat_t *make_sparse_c_matrix(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 2, 1, 2};
    float _Complex values[4] = {
        MAKE_CFLOAT(1.0f, 1.0f),
        MAKE_CFLOAT(2.0f, -1.0f),
        MAKE_CFLOAT(3.0f, 2.0f),
        MAKE_CFLOAT(4.0f, 1.0f),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_c_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);
    if (st != FB_STATUS_SUCCESS) {
        return NULL;
    }
    return mat;
}

static fb_sparse_mat_t *make_sparse_z_matrix(void) {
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
    if (st != FB_STATUS_SUCCESS) {
        return NULL;
    }
    return mat;
}

static void test_fb_sparse_s_syrk_transpose(void) {
    const float dense_a[6] = {1.0f, 0.0f, 2.0f, 0.0f, 3.0f, 4.0f};
    float c_initial[9] = {2.0f, 1.0f, -1.0f, 1.0f, 3.0f, 0.5f, -1.0f, 0.5f, 4.0f};
    float expected[9] = {0.0f};
    float actual[9] = {0.0f};
    float alpha = 0.5f;
    float beta = 0.25f;
    fb_sparse_mat_t *a = make_sparse_s_matrix();
    ASSERT_TRUE(a != NULL, "make_sparse_s_matrix non-null");
    ref_s_syrk(dense_a, 2, 3, FB_SPARSE_TRANSPOSE, alpha, beta, c_initial, expected, 3);
    memcpy(actual, c_initial, sizeof(actual));

    fb_status_t st = fb_sparse_s_syrk(a, FB_SPARSE_FILL_LOWER, FB_SPARSE_TRANSPOSE, alpha, beta, actual, 3);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_syrk transpose status");
    assert_float_matrix_close(actual, expected, 3, 3, 3, 1e-5f, "s_syrk transpose");

    memcpy(actual, c_initial, sizeof(actual));
    st = fb_sparse_s_syrk(a, FB_SPARSE_FILL_LOWER, FB_SPARSE_TRANSPOSE, alpha, beta, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "s_syrk transpose invalid ldc");
    fb_sparse_destroy(a);
}

static void test_fb_sparse_d_syrk_generic_conj_transpose(void) {
    const double dense_a[6] = {1.0, 0.0, 2.0, 0.0, 3.0, 4.0};
    double c_initial[9] = {2.0, 1.0, -1.0, 1.0, 3.0, 0.5, -1.0, 0.5, 4.0};
    double expected[9] = {0.0};
    double actual[9] = {0.0};
    double alpha = 1.25;
    double beta = 0.5;
    fb_sparse_mat_t *a = make_sparse_d_matrix();
    ASSERT_TRUE(a != NULL, "make_sparse_d_matrix non-null");
    ref_d_syrk(dense_a, 2, 3, FB_SPARSE_TRANSPOSE, alpha, beta, c_initial, expected, 3);
    memcpy(actual, c_initial, sizeof(actual));

    fb_status_t st = fb_sparse_syrk(a, FB_SPARSE_FILL_UPPER, FB_SPARSE_CONJUGATE_TRANSPOSE, &alpha, &beta, actual, 3);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "generic d_syrk conj-transpose status");
    assert_double_matrix_close(actual, expected, 3, 3, 3, 1e-12, "generic d_syrk conj-transpose");
    fb_sparse_destroy(a);
}

static void test_fb_sparse_c_syrk_transpose(void) {
    const float _Complex dense_a[6] = {
        MAKE_CFLOAT(1.0f, 1.0f), MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(2.0f, -1.0f),
        MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(3.0f, 2.0f), MAKE_CFLOAT(4.0f, 1.0f),
    };
    float _Complex c_initial[9] = {
        MAKE_CFLOAT(2.0f, 0.0f),  MAKE_CFLOAT(1.0f, 1.0f),  MAKE_CFLOAT(-1.0f, 2.0f),
        MAKE_CFLOAT(1.0f, 1.0f),  MAKE_CFLOAT(3.0f, -1.0f), MAKE_CFLOAT(0.5f, -0.5f),
        MAKE_CFLOAT(-1.0f, 2.0f), MAKE_CFLOAT(0.5f, -0.5f), MAKE_CFLOAT(4.0f, 0.5f),
    };
    float _Complex expected[9] = {0.0f};
    float _Complex actual[9] = {0.0f};
    float _Complex alpha = MAKE_CFLOAT(0.5f, -0.25f);
    float _Complex beta = MAKE_CFLOAT(0.25f, 0.5f);
    fb_sparse_mat_t *a = make_sparse_c_matrix();
    ASSERT_TRUE(a != NULL, "make_sparse_c_matrix non-null");
    ref_c_syrk(dense_a, 2, 3, FB_SPARSE_TRANSPOSE, alpha, beta, c_initial, expected, 3);
    memcpy(actual, c_initial, sizeof(actual));

    fb_status_t st = fb_sparse_c_syrk(a, FB_SPARSE_FILL_LOWER, FB_SPARSE_TRANSPOSE, alpha, beta, actual, 3);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "c_syrk transpose status");
    assert_cfloat_matrix_close(actual, expected, 3, 3, 3, 1e-5f, "c_syrk transpose");
    fb_sparse_destroy(a);
}

static void test_fb_sparse_z_syrk_generic_conj_transpose_rejected(void) {
    double _Complex actual[9] = {
        MAKE_CDOUBLE(2.0, 0.0),  MAKE_CDOUBLE(1.0, 1.0),  MAKE_CDOUBLE(-1.0, 2.0),
        MAKE_CDOUBLE(1.0, 1.0),  MAKE_CDOUBLE(3.0, -1.0), MAKE_CDOUBLE(0.5, -0.5),
        MAKE_CDOUBLE(-1.0, 2.0), MAKE_CDOUBLE(0.5, -0.5), MAKE_CDOUBLE(4.0, 0.5),
    };
    double _Complex original[9] = {
        MAKE_CDOUBLE(2.0, 0.0),  MAKE_CDOUBLE(1.0, 1.0),  MAKE_CDOUBLE(-1.0, 2.0),
        MAKE_CDOUBLE(1.0, 1.0),  MAKE_CDOUBLE(3.0, -1.0), MAKE_CDOUBLE(0.5, -0.5),
        MAKE_CDOUBLE(-1.0, 2.0), MAKE_CDOUBLE(0.5, -0.5), MAKE_CDOUBLE(4.0, 0.5),
    };
    double _Complex alpha = MAKE_CDOUBLE(1.0, 0.25);
    double _Complex beta = MAKE_CDOUBLE(0.5, -0.5);
    fb_sparse_mat_t *a = make_sparse_z_matrix();
    ASSERT_TRUE(a != NULL, "make_sparse_z_matrix non-null");

    fb_status_t st = fb_sparse_syrk(a, FB_SPARSE_FILL_UPPER, FB_SPARSE_CONJUGATE_TRANSPOSE, &alpha, &beta, actual, 3);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_NOT_SUPPORTED, "generic z_syrk conj-transpose rejected");
    assert_cdouble_matrix_close(actual, original, 3, 3, 3, 1e-12, "generic z_syrk unchanged");
    fb_sparse_destroy(a);
}

int main(void) {
    printf("=== sparse syrk transpose tests ===\n");
    test_fb_sparse_s_syrk_transpose();
    test_fb_sparse_d_syrk_generic_conj_transpose();
    test_fb_sparse_c_syrk_transpose();
    test_fb_sparse_z_syrk_generic_conj_transpose_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}