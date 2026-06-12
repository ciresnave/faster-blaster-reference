#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>

static fb_sparse_mat_t *make_sparse_s_lower_trsm_basic(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    float values[3] = {2.0F, 1.0F, 3.0F};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_s_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void assert_float_matrix_eq(const float *actual, const float *expected, int rows, int cols, int ld, float tol,
                                   const char *name) {
    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            char label[128];
            snprintf(label, sizeof(label), "%s[%d,%d]", name, row, col);
            ASSERT_EQ_FLT(actual[row + (col * ld)], expected[row + (col * ld)], tol, label);
        }
    }
}

static void test_fb_sparse_s_trsm_values(void) {
    float b[4] = {2.0F, 7.0F, 4.0F, -1.0F};
    float actual[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float expected[4] = {1.0F, 2.0F, 2.0F, -1.0F};
    fb_sparse_mat_t *mat = make_sparse_s_lower_trsm_basic();

    ASSERT_TRUE(mat != NULL, "make_sparse_s_lower_trsm_basic non-null");

    fb_status_t status = fb_sparse_s_trsm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT,
                                          2, 1.0F, b, 2, actual, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "s_trsm values status");
    assert_float_matrix_eq(actual, expected, 2, 2, 2, 1e-6F, "s_trsm values");

    fb_sparse_destroy(mat);
}

static void test_fb_sparse_s_trsm_invalid_ldx_rejected(void) {
    float b[4] = {2.0F, 7.0F, 4.0F, -1.0F};
    float actual[4] = {9.0F, 8.0F, 7.0F, 6.0F};
    float original[4] = {9.0F, 8.0F, 7.0F, 6.0F};
    fb_sparse_mat_t *mat = make_sparse_s_lower_trsm_basic();

    ASSERT_TRUE(mat != NULL, "make_sparse_s_lower_trsm_basic for invalid ldX non-null");

    fb_status_t status = fb_sparse_s_trsm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT,
                                          2, 1.0F, b, 2, actual, 1);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "s_trsm invalid ldX rejected");
    assert_float_matrix_eq(actual, original, 2, 2, 2, 1e-6F, "s_trsm unchanged");

    fb_sparse_destroy(mat);
}

int main(void) {
    printf("=== fb_sparse_s_trsm basic tests ===\n");
    test_fb_sparse_s_trsm_values();
    test_fb_sparse_s_trsm_invalid_ldx_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}