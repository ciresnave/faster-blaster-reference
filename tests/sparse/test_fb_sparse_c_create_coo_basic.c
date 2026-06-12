#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_c_create_coo_converts_to_csr(void) {
    TEST_CASE("fb_sparse_c_create_coo converts to CSR");

    int row_ind[3] = {1, 0, 1};
    int col_ind[3] = {2, 0, 1};
    float _Complex values[3] = {5.0F, 7.0F, 9.0F};
    fb_sparse_mat_t *mat = NULL;
    int rows = 0;
    int cols = 0;
    int nnz = 0;
    int *out_row_ptr = NULL;
    int *out_col_ind = NULL;
    void *out_values = NULL;
    float _Complex *typed_values = NULL;

    ASSERT_EQ_INT((int)fb_sparse_c_create_coo(&mat, 3, 3, 3, row_ind, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_c_create_coo status");
    ASSERT_TRUE(mat != NULL, "fb_sparse_c_create_coo matrix created");
    ASSERT_EQ_INT((int)fb_sparse_export(mat, &rows, &cols, &nnz, &out_row_ptr, &out_col_ind, &out_values),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_c_create_coo export");
    typed_values = (float _Complex *)out_values;
    ASSERT_EQ_INT(out_row_ptr[0], 0, "fb_sparse_c_create_coo row_ptr[0]");
    ASSERT_EQ_INT(out_row_ptr[1], 1, "fb_sparse_c_create_coo row_ptr[1]");
    ASSERT_EQ_INT(out_row_ptr[2], 3, "fb_sparse_c_create_coo row_ptr[2]");
    ASSERT_EQ_INT(out_row_ptr[3], 3, "fb_sparse_c_create_coo row_ptr[3]");
    ASSERT_EQ_INT(out_col_ind[0], 0, "fb_sparse_c_create_coo col_ind[0]");
    ASSERT_EQ_INT(out_col_ind[1], 2, "fb_sparse_c_create_coo col_ind[1]");
    ASSERT_EQ_INT(out_col_ind[2], 1, "fb_sparse_c_create_coo col_ind[2]");
    ASSERT_EQ_FLT(crealf(typed_values[0]), 7.0F, 1.0E-6F, "fb_sparse_c_create_coo values[0] real");
    ASSERT_EQ_FLT(crealf(typed_values[1]), 5.0F, 1.0E-6F, "fb_sparse_c_create_coo values[1] real");
    ASSERT_EQ_FLT(crealf(typed_values[2]), 9.0F, 1.0E-6F, "fb_sparse_c_create_coo values[2] real");
    ASSERT_EQ_FLT(cimagf(typed_values[0]), 0.0F, 1.0E-6F, "fb_sparse_c_create_coo values[0] imag");
    ASSERT_EQ_FLT(cimagf(typed_values[1]), 0.0F, 1.0E-6F, "fb_sparse_c_create_coo values[1] imag");
    ASSERT_EQ_FLT(cimagf(typed_values[2]), 0.0F, 1.0E-6F, "fb_sparse_c_create_coo values[2] imag");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_c_create_coo_basic");
    test_fb_sparse_c_create_coo_converts_to_csr();
    print_test_summary("fb_sparse_c_create_coo_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
