#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_c_create_csr_wraps_caller_storage(void) {
    TEST_CASE("fb_sparse_c_create_csr wraps caller storage");

    int row_ptr[4] = {0, 1, 2, 3};
    int col_ind[3] = {0, 1, 2};
    float _Complex values[3] = {1.0F, 2.0F, 3.0F};
    fb_sparse_mat_t *mat = NULL;
    int rows = 0;
    int cols = 0;
    int nnz = 0;
    int *out_row_ptr = NULL;
    int *out_col_ind = NULL;
    void *out_values = NULL;

    ASSERT_EQ_INT((int)fb_sparse_c_create_csr(&mat, 3, 3, 3, row_ptr, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_c_create_csr status");
    ASSERT_TRUE(mat != NULL, "fb_sparse_c_create_csr matrix created");
    ASSERT_EQ_INT((int)fb_sparse_get_size(mat, &rows, &cols, &nnz), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_c_create_csr get_size");
    ASSERT_EQ_INT(rows, 3, "fb_sparse_c_create_csr rows");
    ASSERT_EQ_INT(cols, 3, "fb_sparse_c_create_csr cols");
    ASSERT_EQ_INT(nnz, 3, "fb_sparse_c_create_csr nnz");
    ASSERT_EQ_INT((int)fb_sparse_export(mat, &rows, &cols, &nnz, &out_row_ptr, &out_col_ind, &out_values),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_c_create_csr export");
    ASSERT_TRUE(out_row_ptr == row_ptr, "fb_sparse_c_create_csr row_ptr identity");
    ASSERT_TRUE(out_col_ind == col_ind, "fb_sparse_c_create_csr col_ind identity");
    ASSERT_TRUE((float _Complex *)out_values == values, "fb_sparse_c_create_csr values identity");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_c_create_csr_basic");
    test_fb_sparse_c_create_csr_wraps_caller_storage();
    print_test_summary("fb_sparse_c_create_csr_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
