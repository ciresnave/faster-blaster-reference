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

static void ref_c_syr2k(const float _Complex *a, const float _Complex *b, int rows, int cols, float _Complex alpha,
                        float _Complex beta, const float _Complex *c_in, float _Complex *c_out, int ldC) {
    for (int col = 0; col < rows; ++col) {
        for (int row = 0; row <= col; ++row) {
            float _Complex dot_ab = 0.0F;
            float _Complex dot_ba = 0.0F;
            for (int k = 0; k < cols; ++k) {
                dot_ab += a[(row * cols) + k] * b[(col * cols) + k];
                dot_ba += b[(row * cols) + k] * a[(col * cols) + k];
            }
            float _Complex updated = (beta * c_in[row + (col * ldC)]) + (alpha * (dot_ab + dot_ba));
            c_out[row + (col * ldC)] = updated;
            if (row != col) {
                c_out[col + (row * ldC)] = updated;
            }
        }
    }
}

static fb_sparse_mat_t *make_sparse_c_a(void) {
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

static fb_sparse_mat_t *make_sparse_c_b(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 1, 0, 2};
    float _Complex values[4] = {
        MAKE_CFLOAT(2.0F, 0.5F),
        MAKE_CFLOAT(-1.0F, 1.0F),
        MAKE_CFLOAT(1.0F, -2.0F),
        MAKE_CFLOAT(3.0F, 0.0F),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_c_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_c_syr2k_values(void) {
    const float _Complex dense_a[6] = {
        MAKE_CFLOAT(1.0F, 1.0F), MAKE_CFLOAT(0.0F, 0.0F), MAKE_CFLOAT(2.0F, -1.0F),
        MAKE_CFLOAT(0.0F, 0.0F), MAKE_CFLOAT(3.0F, 2.0F), MAKE_CFLOAT(4.0F, 1.0F),
    };
    const float _Complex dense_b[6] = {
        MAKE_CFLOAT(2.0F, 0.5F),  MAKE_CFLOAT(-1.0F, 1.0F), MAKE_CFLOAT(0.0F, 0.0F),
        MAKE_CFLOAT(1.0F, -2.0F), MAKE_CFLOAT(0.0F, 0.0F),  MAKE_CFLOAT(3.0F, 0.0F),
    };
    float _Complex c_initial[4] = {
        MAKE_CFLOAT(1.0F, 0.0F),
        MAKE_CFLOAT(0.5F, -0.25F),
        MAKE_CFLOAT(0.5F, -0.25F),
        MAKE_CFLOAT(2.0F, 1.0F),
    };
    float _Complex expected[4] = {0.0F};
    float _Complex actual[4] = {0.0F};
    float _Complex alpha = MAKE_CFLOAT(0.5F, -0.25F);
    float _Complex beta = MAKE_CFLOAT(0.25F, 0.5F);
    fb_sparse_mat_t *a = make_sparse_c_a();
    fb_sparse_mat_t *b = make_sparse_c_b();

    ASSERT_TRUE(a != NULL, "make_sparse_c_a non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_c_b non-null");

    ref_c_syr2k(dense_a, dense_b, 2, 3, alpha, beta, c_initial, expected, 2);
    memcpy(actual, c_initial, sizeof(actual));

    fb_status_t status = fb_sparse_c_syr2k(a, b, FB_SPARSE_FILL_UPPER, alpha, beta, actual, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "c_syr2k values status");
    assert_cfloat_matrix_close(actual, expected, 2, 2, 2, 1e-5F, "c_syr2k values");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

static void test_fb_sparse_c_syr2k_invalid_ldc_rejected(void) {
    float _Complex actual[4] = {
        MAKE_CFLOAT(1.0F, 0.0F),
        MAKE_CFLOAT(0.5F, -0.25F),
        MAKE_CFLOAT(0.5F, -0.25F),
        MAKE_CFLOAT(2.0F, 1.0F),
    };
    float _Complex original[4] = {
        MAKE_CFLOAT(1.0F, 0.0F),
        MAKE_CFLOAT(0.5F, -0.25F),
        MAKE_CFLOAT(0.5F, -0.25F),
        MAKE_CFLOAT(2.0F, 1.0F),
    };
    fb_sparse_mat_t *a = make_sparse_c_a();
    fb_sparse_mat_t *b = make_sparse_c_b();

    ASSERT_TRUE(a != NULL, "make_sparse_c_a for invalid ldc non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_c_b for invalid ldc non-null");

    fb_status_t status = fb_sparse_c_syr2k(a, b, FB_SPARSE_FILL_UPPER,
                                           MAKE_CFLOAT(0.5F, -0.25F), MAKE_CFLOAT(0.25F, 0.5F), actual, 1);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "c_syr2k invalid ldc rejected");
    assert_cfloat_matrix_close(actual, original, 2, 2, 2, 1e-5F, "c_syr2k unchanged");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

int main(void) {
    printf("=== fb_sparse_c_syr2k basic tests ===\n");
    test_fb_sparse_c_syr2k_values();
    test_fb_sparse_c_syr2k_invalid_ldc_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
