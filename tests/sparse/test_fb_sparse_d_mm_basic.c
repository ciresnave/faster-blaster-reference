#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_d_mm_multiplies_row_major_dense_rhs(void) {
    TEST_CASE("fb_sparse_d_mm multiplies row-major dense rhs");

    int row_ptr[3] = {0, 2, 3};
    int col_ind[3] = {0, 1, 1};
    double values[3] = {1.0, 2.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    double b[4] = {1.0, 3.0, 2.0, 4.0};
    double c[4] = {0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_sparse_d_create_csr(&mat, 2, 2, 3, row_ptr, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_d_mm create");
    ASSERT_EQ_INT((int)fb_sparse_d_mm(mat, FB_SPARSE_NON_TRANSPOSE, 2, 1.0, b, 2, 0.0, c, 2),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_d_mm status");
    ASSERT_EQ_DBL(c[0], 5.0, 1.0E-12, "fb_sparse_d_mm c[0]");
    ASSERT_EQ_DBL(c[1], 11.0, 1.0E-12, "fb_sparse_d_mm c[1]");
    ASSERT_EQ_DBL(c[2], 6.0, 1.0E-12, "fb_sparse_d_mm c[2]");
    ASSERT_EQ_DBL(c[3], 12.0, 1.0E-12, "fb_sparse_d_mm c[3]");
    ASSERT_EQ_INT((int)fb_sparse_d_mm(mat, FB_SPARSE_NON_TRANSPOSE, 2, 1.0, b, 2, 0.0, NULL, 2),
                  (int)FB_STATUS_INVALID_ARG, "fb_sparse_d_mm NULL C");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_d_mm_basic");
    test_fb_sparse_d_mm_multiplies_row_major_dense_rhs();
    print_test_summary("fb_sparse_d_mm_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
