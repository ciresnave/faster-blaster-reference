#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_symm_expands_symmetric_storage(void) {
    TEST_CASE("fb_sparse_symm expands symmetric storage");

    int row_ptr[3] = {0, 1, 3};
    int col_ind[3] = {0, 0, 1};
    float values[3] = {2.0F, 1.0F, 3.0F};
    fb_sparse_mat_t *mat = NULL;
    float alpha = 1.0F;
    float beta = 0.0F;
    float b[4] = {1.0F, 3.0F, 2.0F, 4.0F};
    float c[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_sparse_s_create_csr(&mat, 2, 2, 3, row_ptr, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_symm create");
    ASSERT_EQ_INT((int)fb_sparse_symm(mat, FB_SPARSE_FILL_LOWER, 2, &alpha, b, 2, &beta, c, 2), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_symm status");
    ASSERT_EQ_FLT(c[0], 5.0F, 1.0E-6F, "fb_sparse_symm c[0]");
    ASSERT_EQ_FLT(c[1], 10.0F, 1.0E-6F, "fb_sparse_symm c[1]");
    ASSERT_EQ_FLT(c[2], 8.0F, 1.0E-6F, "fb_sparse_symm c[2]");
    ASSERT_EQ_FLT(c[3], 14.0F, 1.0E-6F, "fb_sparse_symm c[3]");
    ASSERT_EQ_INT((int)fb_sparse_symm(mat, FB_SPARSE_FILL_LOWER, 2, &alpha, b, 2, NULL, c, 2),
                  (int)FB_STATUS_INVALID_ARG, "fb_sparse_symm NULL beta");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_symm_basic");
    test_fb_sparse_symm_expands_symmetric_storage();
    print_test_summary("fb_sparse_symm_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
