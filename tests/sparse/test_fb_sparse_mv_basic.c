#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_mv_honors_transpose_dispatch(void) {
    TEST_CASE("fb_sparse_mv honors transpose dispatch");

    int row_ptr[3] = {0, 2, 3};
    int col_ind[3] = {0, 1, 1};
    double values[3] = {1.0, 2.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    double alpha = 1.0;
    double beta = 0.0;
    double x[2] = {1.0, 1.0};
    double y[2] = {0.0, 0.0};

    ASSERT_EQ_INT((int)fb_sparse_d_create_csr(&mat, 2, 2, 3, row_ptr, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_mv create");
    ASSERT_EQ_INT((int)fb_sparse_mv(mat, FB_SPARSE_TRANSPOSE, &alpha, x, &beta, y), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_mv status");
    ASSERT_EQ_DBL(y[0], 1.0, 1.0E-12, "fb_sparse_mv y[0]");
    ASSERT_EQ_DBL(y[1], 5.0, 1.0E-12, "fb_sparse_mv y[1]");
    ASSERT_EQ_INT((int)fb_sparse_mv(mat, FB_SPARSE_NON_TRANSPOSE, NULL, x, &beta, y), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_mv NULL alpha");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_mv_basic");
    test_fb_sparse_mv_honors_transpose_dispatch();
    print_test_summary("fb_sparse_mv_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
