#include "fb_sparse.h"
#include "test_common.h"

static fb_sparse_mat_t *make_sparse_d_diag(void) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    double values[2] = {1.0, 1.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_d_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return status == FB_STATUS_SUCCESS ? mat : NULL;
}

static void test_fb_sparse_set_matrix_type_accepts_valid_matrix(void) {
    TEST_CASE("fb_sparse_set_matrix_type accepts a valid matrix");

    fb_sparse_mat_t *mat = make_sparse_d_diag();
    ASSERT_TRUE(mat != NULL, "fb_sparse_set_matrix_type matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_set_matrix_type(mat, FB_SPARSE_MATRIX_SYMMETRIC), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_set_matrix_type status");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_set_matrix_type_rejects_null_matrix(void) {
    TEST_CASE("fb_sparse_set_matrix_type rejects NULL matrix");

    ASSERT_EQ_INT((int)fb_sparse_set_matrix_type(NULL, FB_SPARSE_MATRIX_GENERAL), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_set_matrix_type NULL matrix");
}

int main(void) {
    TEST_SUITE("fb_sparse_set_matrix_type_basic");
    test_fb_sparse_set_matrix_type_accepts_valid_matrix();
    test_fb_sparse_set_matrix_type_rejects_null_matrix();
    print_test_summary("fb_sparse_set_matrix_type_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
