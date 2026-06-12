#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_d_symm_expands_symmetric_storage(void) {
    TEST_CASE("fb_sparse_d_symm expands symmetric storage");

    int row_ptr[3] = {0, 1, 3};
    int col_ind[3] = {0, 0, 1};
    double values[3] = {2.0, 1.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    double b[4] = {1.0, 3.0, 2.0, 4.0};
    double c[4] = {0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_sparse_d_create_csr(&mat, 2, 2, 3, row_ptr, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_d_symm create");
    ASSERT_EQ_INT((int)fb_sparse_d_symm(mat, FB_SPARSE_FILL_LOWER, 2, 1.0, b, 2, 0.0, c, 2), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_d_symm status");
    ASSERT_EQ_DBL(c[0], 5.0, 1.0E-12, "fb_sparse_d_symm c[0]");
    ASSERT_EQ_DBL(c[1], 10.0, 1.0E-12, "fb_sparse_d_symm c[1]");
    ASSERT_EQ_DBL(c[2], 8.0, 1.0E-12, "fb_sparse_d_symm c[2]");
    ASSERT_EQ_DBL(c[3], 14.0, 1.0E-12, "fb_sparse_d_symm c[3]");
    ASSERT_EQ_INT((int)fb_sparse_d_symm(mat, FB_SPARSE_FILL_LOWER, 2, 1.0, b, 1, 0.0, c, 2), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_d_symm invalid ldB");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_d_symm_basic");
    test_fb_sparse_d_symm_expands_symmetric_storage();
    print_test_summary("fb_sparse_d_symm_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
