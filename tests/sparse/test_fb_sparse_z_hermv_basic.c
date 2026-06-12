#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_z_hermv_expands_conjugate_symmetric_storage(void) {
    TEST_CASE("fb_sparse_z_hermv expands conjugate symmetric storage");

    int row_ptr[3] = {0, 1, 3};
    int col_ind[3] = {0, 0, 1};
    double _Complex values[3] = {2.0, 1.0 + (1.0 * _Complex_I), 3.0};
    fb_sparse_mat_t *mat = NULL;
    double _Complex x[2] = {1.0, 2.0};
    double _Complex y[2] = {0.0, 0.0};

    ASSERT_EQ_INT((int)fb_sparse_z_create_csr(&mat, 2, 2, 3, row_ptr, col_ind, values), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_z_hermv create");
    ASSERT_EQ_INT((int)fb_sparse_z_hermv(mat, FB_SPARSE_FILL_LOWER, 1.0, x, 0.0, y), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_z_hermv status");
    ASSERT_EQ_DBL(creal(y[0]), 4.0, 1.0E-12, "fb_sparse_z_hermv y[0] real");
    ASSERT_EQ_DBL(cimag(y[0]), -2.0, 1.0E-12, "fb_sparse_z_hermv y[0] imag");
    ASSERT_EQ_DBL(creal(y[1]), 7.0, 1.0E-12, "fb_sparse_z_hermv y[1] real");
    ASSERT_EQ_DBL(cimag(y[1]), 1.0, 1.0E-12, "fb_sparse_z_hermv y[1] imag");
    ASSERT_EQ_INT((int)fb_sparse_z_hermv(mat, FB_SPARSE_FILL_LOWER, 1.0, x, 0.0, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_z_hermv NULL y");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_z_hermv_basic");
    test_fb_sparse_z_hermv_expands_conjugate_symmetric_storage();
    print_test_summary("fb_sparse_z_hermv_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
