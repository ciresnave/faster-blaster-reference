#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_spmv_dispatches_double_matvec(void) {
    TEST_CASE("fb_sparse_spmv dispatches double matvec");

    int row_ptr[4] = {0, 1, 2, 3};
    int col_ind[3] = {0, 1, 2};
    double values[3] = {2.0, 3.0, 4.0};
    fb_sparse_mat_t *mat = NULL;
    double alpha = 1.0;
    double beta = 0.0;
    double x[3] = {1.0, 2.0, 3.0};
    double y[3] = {0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_sparse_d_create_csr(&mat, 3, 3, 3, row_ptr, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_spmv create");
    ASSERT_EQ_INT((int)fb_sparse_spmv(mat, FB_SPARSE_NON_TRANSPOSE, &alpha, x, &beta, y), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_spmv status");
    ASSERT_EQ_DBL(y[0], 2.0, 1.0E-12, "fb_sparse_spmv y[0]");
    ASSERT_EQ_DBL(y[1], 6.0, 1.0E-12, "fb_sparse_spmv y[1]");
    ASSERT_EQ_DBL(y[2], 12.0, 1.0E-12, "fb_sparse_spmv y[2]");
    ASSERT_EQ_INT((int)fb_sparse_spmv(mat, FB_SPARSE_NON_TRANSPOSE, &alpha, x, &beta, NULL),
                  (int)FB_STATUS_INVALID_ARG, "fb_sparse_spmv NULL y");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_spmv_dispatch_basic");
    test_fb_sparse_spmv_dispatches_double_matvec();
    print_test_summary("fb_sparse_spmv_dispatch_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
