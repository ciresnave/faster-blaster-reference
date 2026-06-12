#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_symv_expands_symmetric_storage(void) {
    TEST_CASE("fb_sparse_symv expands symmetric storage");

    int row_ptr[3] = {0, 1, 3};
    int col_ind[3] = {0, 0, 1};
    float values[3] = {2.0F, 1.0F, 3.0F};
    fb_sparse_mat_t *mat = NULL;
    float alpha = 1.0F;
    float beta = 0.0F;
    float x[2] = {1.0F, 2.0F};
    float y[2] = {0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_sparse_s_create_csr(&mat, 2, 2, 3, row_ptr, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_symv create");
    ASSERT_EQ_INT((int)fb_sparse_symv(mat, FB_SPARSE_FILL_LOWER, &alpha, x, &beta, y), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_symv status");
    ASSERT_EQ_FLT(y[0], 4.0F, 1.0E-6F, "fb_sparse_symv y[0]");
    ASSERT_EQ_FLT(y[1], 7.0F, 1.0E-6F, "fb_sparse_symv y[1]");
    ASSERT_EQ_INT((int)fb_sparse_symv(mat, FB_SPARSE_FILL_LOWER, NULL, x, &beta, y), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_symv NULL alpha");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_symv_basic");
    test_fb_sparse_symv_expands_symmetric_storage();
    print_test_summary("fb_sparse_symv_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
