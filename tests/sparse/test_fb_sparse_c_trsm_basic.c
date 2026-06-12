#include "complex_math_builtins.h"
#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>

#define MAKE_CFLOAT(r, i) (__builtin_complex((float)(r), (float)(i)))

static fb_sparse_mat_t *make_sparse_c_lower_trsm_basic(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    float _Complex values[3] = {
        MAKE_CFLOAT(2.0F, 1.0F),
        MAKE_CFLOAT(1.0F, -2.0F),
        MAKE_CFLOAT(3.0F, -1.0F),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_c_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void assert_cfloat_matrix_eq(const float _Complex *actual, const float _Complex *expected, int rows, int cols,
                                    int ld, float tol, const char *name) {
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

static void test_fb_sparse_c_trsm_values(void) {
    float _Complex b[4] = {
        MAKE_CFLOAT(1.0F, 3.0F),
        MAKE_CFLOAT(8.0F, -6.0F),
        MAKE_CFLOAT(-2.5F, 0.0F),
        MAKE_CFLOAT(2.25F, 6.75F),
    };
    float _Complex actual[4] = {
        MAKE_CFLOAT(0.0F, 0.0F),
        MAKE_CFLOAT(0.0F, 0.0F),
        MAKE_CFLOAT(0.0F, 0.0F),
        MAKE_CFLOAT(0.0F, 0.0F),
    };
    float _Complex expected[4] = {
        MAKE_CFLOAT(1.0F, 1.0F),
        MAKE_CFLOAT(2.0F, -1.0F),
        MAKE_CFLOAT(-1.0F, 0.5F),
        MAKE_CFLOAT(0.25F, 1.5F),
    };
    fb_sparse_mat_t *mat = make_sparse_c_lower_trsm_basic();

    ASSERT_TRUE(mat != NULL, "make_sparse_c_lower_trsm_basic non-null");

    fb_status_t status = fb_sparse_c_trsm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT,
                                          2, MAKE_CFLOAT(1.0F, 0.0F), b, 2, actual, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "c_trsm values status");
    assert_cfloat_matrix_eq(actual, expected, 2, 2, 2, 1e-5F, "c_trsm values");

    fb_sparse_destroy(mat);
}

static void test_fb_sparse_c_trsm_null_b_rejected(void) {
    float _Complex actual[4] = {
        MAKE_CFLOAT(3.0F, -2.0F),
        MAKE_CFLOAT(1.0F, 4.0F),
        MAKE_CFLOAT(-1.0F, 0.5F),
        MAKE_CFLOAT(0.25F, 1.5F),
    };
    float _Complex original[4] = {
        MAKE_CFLOAT(3.0F, -2.0F),
        MAKE_CFLOAT(1.0F, 4.0F),
        MAKE_CFLOAT(-1.0F, 0.5F),
        MAKE_CFLOAT(0.25F, 1.5F),
    };
    fb_sparse_mat_t *mat = make_sparse_c_lower_trsm_basic();

    ASSERT_TRUE(mat != NULL, "make_sparse_c_lower_trsm_basic for null b non-null");

    fb_status_t status = fb_sparse_c_trsm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT,
                                          2, MAKE_CFLOAT(1.0F, 0.0F), NULL, 2, actual, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "c_trsm null B rejected");
    assert_cfloat_matrix_eq(actual, original, 2, 2, 2, 1e-5F, "c_trsm unchanged");

    fb_sparse_destroy(mat);
}

int main(void) {
    printf("=== fb_sparse_c_trsm basic tests ===\n");
    test_fb_sparse_c_trsm_values();
    test_fb_sparse_c_trsm_null_b_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}