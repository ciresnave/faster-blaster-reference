#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_c_mm_multiplies_complex_dense_rhs(void) {
    TEST_CASE("fb_sparse_c_mm multiplies complex dense rhs");

    int row_ptr[3] = {0, 2, 3};
    int col_ind[3] = {0, 1, 1};
    float _Complex values[3] = {1.0F + (1.0F * _Complex_I), 2.0F, 3.0F};
    fb_sparse_mat_t *mat = NULL;
    float _Complex b[4] = {1.0F, 3.0F, 2.0F, 4.0F};
    float _Complex c[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_sparse_c_create_csr(&mat, 2, 2, 3, row_ptr, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_c_mm create");
    ASSERT_EQ_INT((int)fb_sparse_c_mm(mat, FB_SPARSE_NON_TRANSPOSE, 2, 1.0F, b, 2, 0.0F, c, 2),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_c_mm status");
    ASSERT_EQ_FLT(crealf(c[0]), 5.0F, 1.0E-6F, "fb_sparse_c_mm c[0] real");
    ASSERT_EQ_FLT(cimagf(c[0]), 1.0F, 1.0E-6F, "fb_sparse_c_mm c[0] imag");
    ASSERT_EQ_FLT(crealf(c[1]), 11.0F, 1.0E-6F, "fb_sparse_c_mm c[1] real");
    ASSERT_EQ_FLT(cimagf(c[1]), 3.0F, 1.0E-6F, "fb_sparse_c_mm c[1] imag");
    ASSERT_EQ_FLT(crealf(c[2]), 6.0F, 1.0E-6F, "fb_sparse_c_mm c[2] real");
    ASSERT_EQ_FLT(cimagf(c[2]), 0.0F, 1.0E-6F, "fb_sparse_c_mm c[2] imag");
    ASSERT_EQ_FLT(crealf(c[3]), 12.0F, 1.0E-6F, "fb_sparse_c_mm c[3] real");
    ASSERT_EQ_FLT(cimagf(c[3]), 0.0F, 1.0E-6F, "fb_sparse_c_mm c[3] imag");
    ASSERT_EQ_INT((int)fb_sparse_c_mm(mat, FB_SPARSE_NON_TRANSPOSE, 2, 1.0F, b, 2, 0.0F, NULL, 2),
                  (int)FB_STATUS_INVALID_ARG, "fb_sparse_c_mm NULL C");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_c_mm_basic");
    test_fb_sparse_c_mm_multiplies_complex_dense_rhs();
    print_test_summary("fb_sparse_c_mm_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
