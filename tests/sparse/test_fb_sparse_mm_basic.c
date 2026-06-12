#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_mm_honors_transpose_dispatch(void) {
    TEST_CASE("fb_sparse_mm honors transpose dispatch");

    int row_ptr[3] = {0, 2, 3};
    int col_ind[3] = {0, 1, 1};
    double values[3] = {1.0, 2.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    double alpha = 1.0;
    double beta = 0.0;
    double b[4] = {1.0, 3.0, 2.0, 4.0};
    double c[4] = {0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_sparse_d_create_csr(&mat, 2, 2, 3, row_ptr, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_mm create");
    ASSERT_EQ_INT((int)fb_sparse_mm(mat, FB_SPARSE_TRANSPOSE, 2, &alpha, b, 2, &beta, c, 2),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_mm status");
    ASSERT_EQ_DBL(c[0], 1.0, 1.0E-12, "fb_sparse_mm c[0]");
    ASSERT_EQ_DBL(c[1], 3.0, 1.0E-12, "fb_sparse_mm c[1]");
    ASSERT_EQ_DBL(c[2], 8.0, 1.0E-12, "fb_sparse_mm c[2]");
    ASSERT_EQ_DBL(c[3], 18.0, 1.0E-12, "fb_sparse_mm c[3]");
    ASSERT_EQ_INT((int)fb_sparse_mm(mat, FB_SPARSE_NON_TRANSPOSE, 2, NULL, b, 2, &beta, c, 2),
                  (int)FB_STATUS_INVALID_ARG, "fb_sparse_mm NULL alpha");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_mm_basic");
    test_fb_sparse_mm_honors_transpose_dispatch();
    print_test_summary("fb_sparse_mm_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
