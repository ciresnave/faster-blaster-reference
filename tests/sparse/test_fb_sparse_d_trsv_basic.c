#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>

static fb_sparse_mat_t *make_sparse_d_lower_trsv_basic(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    double values[3] = {2.0, 1.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_d_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_d_nonsquare_trsv_basic(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    double values[3] = {2.0, 1.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_d_create_coo(&mat, 2, 3, 3, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_d_trsv_values(void) {
    double y[2] = {2.0, 7.0};
    double actual[2] = {0.0, 0.0};
    fb_sparse_mat_t *mat = make_sparse_d_lower_trsv_basic();

    ASSERT_TRUE(mat != NULL, "make_sparse_d_lower_trsv_basic non-null");

    fb_status_t status =
        fb_sparse_d_trsv(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1.0, y, actual);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "d_trsv values status");
    ASSERT_EQ_DBL(actual[0], 1.0, 1e-12, "d_trsv x[0]");
    ASSERT_EQ_DBL(actual[1], 2.0, 1e-12, "d_trsv x[1]");

    fb_sparse_destroy(mat);
}

static void test_fb_sparse_d_trsv_nonsquare_rejected(void) {
    double y[2] = {2.0, 7.0};
    double actual[2] = {9.0, -3.0};
    fb_sparse_mat_t *mat = make_sparse_d_nonsquare_trsv_basic();

    ASSERT_TRUE(mat != NULL, "make_sparse_d_nonsquare_trsv_basic non-null");

    fb_status_t status =
        fb_sparse_d_trsv(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1.0, y, actual);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "d_trsv nonsquare rejected");
    ASSERT_EQ_DBL(actual[0], 9.0, 1e-12, "d_trsv unchanged[0]");
    ASSERT_EQ_DBL(actual[1], -3.0, 1e-12, "d_trsv unchanged[1]");

    fb_sparse_destroy(mat);
}

int main(void) {
    printf("=== fb_sparse_d_trsv basic tests ===\n");
    test_fb_sparse_d_trsv_values();
    test_fb_sparse_d_trsv_nonsquare_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}