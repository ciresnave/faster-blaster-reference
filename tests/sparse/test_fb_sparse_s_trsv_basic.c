#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>

static fb_sparse_mat_t *make_sparse_s_lower_trsv_basic(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    float values[3] = {2.0f, 1.0f, 3.0f};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_s_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_s_trsv_values(void) {
    float y[2] = {2.0f, 7.0f};
    float actual[2] = {0.0f, 0.0f};
    fb_sparse_mat_t *mat = make_sparse_s_lower_trsv_basic();

    ASSERT_TRUE(mat != NULL, "make_sparse_s_lower_trsv_basic non-null");

    fb_status_t status =
        fb_sparse_s_trsv(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1.0f, y, actual);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "s_trsv values status");
    ASSERT_EQ_FLT(actual[0], 1.0f, 1e-6f, "s_trsv x[0]");
    ASSERT_EQ_FLT(actual[1], 2.0f, 1e-6f, "s_trsv x[1]");

    fb_sparse_destroy(mat);
}

static void test_fb_sparse_s_trsv_null_x_rejected(void) {
    float y[2] = {2.0f, 7.0f};
    fb_sparse_mat_t *mat = make_sparse_s_lower_trsv_basic();

    ASSERT_TRUE(mat != NULL, "make_sparse_s_lower_trsv_basic for null x non-null");

    fb_status_t status =
        fb_sparse_s_trsv(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1.0f, y, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "s_trsv null x rejected");

    fb_sparse_destroy(mat);
}

int main(void) {
    printf("=== fb_sparse_s_trsv basic tests ===\n");
    test_fb_sparse_s_trsv_values();
    test_fb_sparse_s_trsv_null_x_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}