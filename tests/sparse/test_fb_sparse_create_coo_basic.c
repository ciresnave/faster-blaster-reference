#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_create_coo_creates_float_matrix(void) {
    TEST_CASE("fb_sparse_create_coo creates a float matrix");

    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    float values[2] = {3.0F, 5.0F};
    fb_sparse_mat_t *mat = NULL;
    int rows = 0;
    int cols = 0;
    int nnz = 0;

    ASSERT_EQ_INT((int)fb_sparse_create_coo(&mat, 0, 2, 2, 2, row_ind, col_ind, values),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_create_coo status");
    ASSERT_TRUE(mat != NULL, "fb_sparse_create_coo output created");
    ASSERT_EQ_INT((int)fb_sparse_get_size(mat, &rows, &cols, &nnz), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_create_coo get_size");
    ASSERT_EQ_INT(rows, 2, "fb_sparse_create_coo rows");
    ASSERT_EQ_INT(cols, 2, "fb_sparse_create_coo cols");
    ASSERT_EQ_INT(nnz, 2, "fb_sparse_create_coo nnz");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_create_coo_rejects_unknown_dtype(void) {
    TEST_CASE("fb_sparse_create_coo rejects unknown dtype");

    int row_ind[1] = {0};
    int col_ind[1] = {0};
    float values[1] = {0.0F};
    fb_sparse_mat_t *mat = NULL;

    ASSERT_EQ_INT((int)fb_sparse_create_coo(&mat, 99, 1, 1, 1, row_ind, col_ind, values),
                  (int)FB_STATUS_INVALID_ARG, "fb_sparse_create_coo unknown dtype");
    ASSERT_TRUE(mat == NULL, "fb_sparse_create_coo preserves NULL output");
}

int main(void) {
    TEST_SUITE("fb_sparse_create_coo_basic");
    test_fb_sparse_create_coo_creates_float_matrix();
    test_fb_sparse_create_coo_rejects_unknown_dtype();
    print_test_summary("fb_sparse_create_coo_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
