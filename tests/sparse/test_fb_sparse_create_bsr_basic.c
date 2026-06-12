#include "fb_sparse.h"
#include "test_common.h"

static void test_fb_sparse_create_bsr_creates_float_matrix(void) {
    TEST_CASE("fb_sparse_create_bsr creates a float matrix");

    int row_ptr[3] = {0, 1, 2};
    int col_ind[2] = {0, 1};
    float values[2] = {3.0F, 5.0F};
    fb_sparse_mat_t *mat = NULL;
    int rows = 0;
    int cols = 0;
    int nnz = 0;

    ASSERT_EQ_INT((int)fb_sparse_create_bsr(&mat, 0, 2, 2, 2, 1, row_ptr, col_ind, values),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_create_bsr status");
    ASSERT_TRUE(mat != NULL, "fb_sparse_create_bsr output created");
    ASSERT_EQ_INT((int)fb_sparse_get_size(mat, &rows, &cols, &nnz), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_create_bsr get_size");
    ASSERT_EQ_INT(rows, 2, "fb_sparse_create_bsr rows");
    ASSERT_EQ_INT(cols, 2, "fb_sparse_create_bsr cols");
    ASSERT_EQ_INT(nnz, 2, "fb_sparse_create_bsr nnz");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_create_bsr_rejects_unknown_dtype(void) {
    TEST_CASE("fb_sparse_create_bsr rejects unknown dtype");

    int row_ptr[2] = {0, 0};
    int col_ind[1] = {0};
    float values[1] = {0.0F};
    fb_sparse_mat_t *mat = NULL;

    ASSERT_EQ_INT((int)fb_sparse_create_bsr(&mat, 99, 1, 1, 0, 1, row_ptr, col_ind, values),
                  (int)FB_STATUS_INVALID_ARG, "fb_sparse_create_bsr unknown dtype");
    ASSERT_TRUE(mat == NULL, "fb_sparse_create_bsr preserves NULL output");
}

int main(void) {
    TEST_SUITE("fb_sparse_create_bsr_basic");
    test_fb_sparse_create_bsr_creates_float_matrix();
    test_fb_sparse_create_bsr_rejects_unknown_dtype();
    print_test_summary("fb_sparse_create_bsr_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
