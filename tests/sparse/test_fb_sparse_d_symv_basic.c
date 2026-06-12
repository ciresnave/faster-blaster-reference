#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_d_symv_expands_symmetric_storage(void) {
    TEST_CASE("fb_sparse_d_symv expands symmetric storage");

    int row_ptr[3] = {0, 1, 3};
    int col_ind[3] = {0, 0, 1};
    double values[3] = {2.0, 1.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    double x[2] = {1.0, 2.0};
    double y[2] = {0.0, 0.0};

    ASSERT_EQ_INT((int)fb_sparse_d_create_csr(&mat, 2, 2, 3, row_ptr, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_d_symv create");
    ASSERT_EQ_INT((int)fb_sparse_d_symv(mat, FB_SPARSE_FILL_LOWER, 1.0, x, 0.0, y), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_d_symv status");
    ASSERT_EQ_DBL(y[0], 4.0, 1.0E-12, "fb_sparse_d_symv y[0]");
    ASSERT_EQ_DBL(y[1], 7.0, 1.0E-12, "fb_sparse_d_symv y[1]");
    ASSERT_EQ_INT((int)fb_sparse_d_symv(mat, FB_SPARSE_FILL_LOWER, 1.0, x, 0.0, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_d_symv NULL y");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_d_symv_basic");
    test_fb_sparse_d_symv_expands_symmetric_storage();
    print_test_summary("fb_sparse_d_symv_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
