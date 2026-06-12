#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_c_mv_supports_conjugate_transpose(void) {
    TEST_CASE("fb_sparse_c_mv supports conjugate transpose");

    int row_ptr[3] = {0, 2, 3};
    int col_ind[3] = {0, 1, 1};
    float _Complex values[3] = {1.0F + (1.0F * _Complex_I), 2.0F, 3.0F};
    fb_sparse_mat_t *mat = NULL;
    float _Complex x[2] = {1.0F, 1.0F};
    float _Complex y[2] = {0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_sparse_c_create_csr(&mat, 2, 2, 3, row_ptr, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_c_mv create");
    ASSERT_EQ_INT((int)fb_sparse_c_mv(mat, FB_SPARSE_CONJUGATE_TRANSPOSE, 1.0F, x, 0.0F, y),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_c_mv status");
    ASSERT_EQ_FLT(crealf(y[0]), 1.0F, 1.0E-6F, "fb_sparse_c_mv y[0] real");
    ASSERT_EQ_FLT(cimagf(y[0]), -1.0F, 1.0E-6F, "fb_sparse_c_mv y[0] imag");
    ASSERT_EQ_FLT(crealf(y[1]), 5.0F, 1.0E-6F, "fb_sparse_c_mv y[1] real");
    ASSERT_EQ_FLT(cimagf(y[1]), 0.0F, 1.0E-6F, "fb_sparse_c_mv y[1] imag");
    ASSERT_EQ_INT((int)fb_sparse_c_mv(mat, FB_SPARSE_NON_TRANSPOSE, 1.0F, x, 0.0F, NULL),
                  (int)FB_STATUS_INVALID_ARG, "fb_sparse_c_mv NULL y");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_c_mv_basic");
    test_fb_sparse_c_mv_supports_conjugate_transpose();
    print_test_summary("fb_sparse_c_mv_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
