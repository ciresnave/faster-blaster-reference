/*
 * test_fb_sparse_spmv_basic.c — 3×3 CSR SpMV with known values
 */
#include "fb_sparse.h"
#include "test_common.h"

int main(void) {
    printf("=== fb_sparse SpMV tests ===\n");

    /*
     * A = [[1, 0, 2],    row_ptr = [0, 2, 3, 5]
     *      [0, 3, 0],    col_ind = [0, 2, 1, 0, 2]
     *      [4, 0, 5]]    values  = [1, 2, 3, 4, 5]
     *
     * x = [1, 2, 3]
     * y_expected = A*x = [1+6, 6, 4+15] = [7, 6, 19]
     */
    int row_ptr[4] = {0, 2, 3, 5};
    int col_ind[5] = {0, 2, 1, 0, 2};
    float values[5] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f};

    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_s_create_csr(&mat, 3, 3, 5, row_ptr, col_ind, values);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "create_csr status");
    ASSERT_TRUE(mat != NULL, "mat non-NULL");

    float alpha = 1.0f;
    float beta = 0.0f;
    float x[3] = {1.0f, 2.0f, 3.0f};
    float y[3] = {0.0f, 0.0f, 0.0f};

    st = fb_sparse_spmv(mat, FB_SPARSE_NON_TRANSPOSE, &alpha, x, &beta, y);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "spmv status");
    ASSERT_EQ_FLT(y[0], 7.0f, 1e-5f, "y[0]=7");
    ASSERT_EQ_FLT(y[1], 6.0f, 1e-5f, "y[1]=6");
    ASSERT_EQ_FLT(y[2], 19.0f, 1e-5f, "y[2]=19");
    st = fb_sparse_spmv(mat, FB_SPARSE_NON_TRANSPOSE, &alpha, x, &beta, NULL);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "spmv null y rejected");

    fb_sparse_destroy(mat);

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
