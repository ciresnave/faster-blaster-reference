#include "complex_math_builtins.h"
#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>
#include <string.h>

#define MAKE_CFLOAT(r, i) (__builtin_complex((float)(r), (float)(i)))

static void assert_cfloat_matrix_close(const float _Complex *actual, const float _Complex *expected, int rows,
                                       int cols, int ld, float tol, const char *name) {
    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            char real_label[128];
            char imag_label[128];
            snprintf(real_label, sizeof(real_label), "%s[%d,%d].real", name, row, col);
            snprintf(imag_label, sizeof(imag_label), "%s[%d,%d].imag", name, row, col);
            ASSERT_EQ_FLT(crealf(actual[row + (col * ld)]), crealf(expected[row + (col * ld)]), tol, real_label);
            ASSERT_EQ_FLT(cimagf(actual[row + (col * ld)]), cimagf(expected[row + (col * ld)]), tol, imag_label);
        }
    }
}

static void ref_c_syrk(const float _Complex *a, int rows, int cols, fb_sparse_operation_t op, float _Complex alpha,
                       float _Complex beta, const float _Complex *c_in, float _Complex *c_out, int ld) {
    int n = (op == FB_SPARSE_NON_TRANSPOSE) ? rows : cols;
    int inner = (op == FB_SPARSE_NON_TRANSPOSE) ? cols : rows;

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row <= col; ++row) {
            float _Complex dot = 0.0F;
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

static fb_sparse_mat_t *make_sparse_c_matrix(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 2, 1, 2};
    float _Complex values[4] = {
        MAKE_CFLOAT(1.0F, 1.0F),
        MAKE_CFLOAT(2.0F, -1.0F),
        MAKE_CFLOAT(3.0F, 2.0F),
        MAKE_CFLOAT(4.0F, 1.0F),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_c_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_c_syrk_transpose_values(void) {
    const float _Complex dense_a[6] = {
        MAKE_CFLOAT(1.0F, 1.0F), MAKE_CFLOAT(0.0F, 0.0F), MAKE_CFLOAT(2.0F, -1.0F),
        MAKE_CFLOAT(0.0F, 0.0F), MAKE_CFLOAT(3.0F, 2.0F), MAKE_CFLOAT(4.0F, 1.0F),
    };
    float _Complex c_initial[9] = {
        MAKE_CFLOAT(2.0F, 0.0F),  MAKE_CFLOAT(1.0F, 1.0F),  MAKE_CFLOAT(-1.0F, 2.0F),
        MAKE_CFLOAT(1.0F, 1.0F),  MAKE_CFLOAT(3.0F, -1.0F), MAKE_CFLOAT(0.5F, -0.5F),
        MAKE_CFLOAT(-1.0F, 2.0F), MAKE_CFLOAT(0.5F, -0.5F), MAKE_CFLOAT(4.0F, 0.5F),
    };
    float _Complex expected[9] = {0.0F};
    float _Complex actual[9] = {0.0F};
    float _Complex alpha = MAKE_CFLOAT(0.5F, -0.25F);
    float _Complex beta = MAKE_CFLOAT(0.25F, 0.5F);
    fb_sparse_mat_t *mat = make_sparse_c_matrix();

    ASSERT_TRUE(mat != NULL, "make_sparse_c_matrix non-null");

    ref_c_syrk(dense_a, 2, 3, FB_SPARSE_TRANSPOSE, alpha, beta, c_initial, expected, 3);
    memcpy(actual, c_initial, sizeof(actual));

    fb_status_t status = fb_sparse_c_syrk(mat, FB_SPARSE_FILL_LOWER, FB_SPARSE_TRANSPOSE, alpha, beta, actual, 3);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "c_syrk transpose status");
    assert_cfloat_matrix_close(actual, expected, 3, 3, 3, 1e-5F, "c_syrk transpose");

    fb_sparse_destroy(mat);
}

static void test_fb_sparse_c_syrk_invalid_ldc_rejected(void) {
    float _Complex actual[9] = {
        MAKE_CFLOAT(2.0F, 0.0F),  MAKE_CFLOAT(1.0F, 1.0F),  MAKE_CFLOAT(-1.0F, 2.0F),
        MAKE_CFLOAT(1.0F, 1.0F),  MAKE_CFLOAT(3.0F, -1.0F), MAKE_CFLOAT(0.5F, -0.5F),
        MAKE_CFLOAT(-1.0F, 2.0F), MAKE_CFLOAT(0.5F, -0.5F), MAKE_CFLOAT(4.0F, 0.5F),
    };
    float _Complex original[9] = {
        MAKE_CFLOAT(2.0F, 0.0F),  MAKE_CFLOAT(1.0F, 1.0F),  MAKE_CFLOAT(-1.0F, 2.0F),
        MAKE_CFLOAT(1.0F, 1.0F),  MAKE_CFLOAT(3.0F, -1.0F), MAKE_CFLOAT(0.5F, -0.5F),
        MAKE_CFLOAT(-1.0F, 2.0F), MAKE_CFLOAT(0.5F, -0.5F), MAKE_CFLOAT(4.0F, 0.5F),
    };
    fb_sparse_mat_t *mat = make_sparse_c_matrix();

    ASSERT_TRUE(mat != NULL, "make_sparse_c_matrix for invalid ldc non-null");

    fb_status_t status = fb_sparse_c_syrk(mat, FB_SPARSE_FILL_LOWER, FB_SPARSE_TRANSPOSE,
                                          MAKE_CFLOAT(0.5F, -0.25F), MAKE_CFLOAT(0.25F, 0.5F), actual, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "c_syrk invalid ldc rejected");
    assert_cfloat_matrix_close(actual, original, 3, 3, 3, 1e-5F, "c_syrk unchanged");

    fb_sparse_destroy(mat);
}

int main(void) {
    printf("=== fb_sparse_c_syrk basic tests ===\n");
    test_fb_sparse_c_syrk_transpose_values();
    test_fb_sparse_c_syrk_invalid_ldc_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
