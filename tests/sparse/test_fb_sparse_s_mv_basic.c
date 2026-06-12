#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_s_mv_supports_transpose(void) {
    TEST_CASE("fb_sparse_s_mv supports transpose");

    int row_ptr[3] = {0, 2, 3};
    int col_ind[3] = {0, 1, 1};
    float values[3] = {1.0F, 2.0F, 3.0F};
    fb_sparse_mat_t *mat = NULL;
    float x[2] = {1.0F, 1.0F};
    float y[2] = {0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_sparse_s_create_csr(&mat, 2, 2, 3, row_ptr, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_s_mv create");
    ASSERT_EQ_INT((int)fb_sparse_s_mv(mat, FB_SPARSE_TRANSPOSE, 1.0F, x, 0.0F, y), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_s_mv status");
    ASSERT_EQ_FLT(y[0], 1.0F, 1.0E-6F, "fb_sparse_s_mv y[0]");
    ASSERT_EQ_FLT(y[1], 5.0F, 1.0E-6F, "fb_sparse_s_mv y[1]");
    ASSERT_EQ_INT((int)fb_sparse_s_mv(mat, FB_SPARSE_NON_TRANSPOSE, 1.0F, x, 0.0F, NULL),
                  (int)FB_STATUS_INVALID_ARG, "fb_sparse_s_mv NULL y");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_s_mv_basic");
    test_fb_sparse_s_mv_supports_transpose();
    print_test_summary("fb_sparse_s_mv_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
