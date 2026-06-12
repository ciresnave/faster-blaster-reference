#include "fb_sparse.h"
#include "test_common.h"

#include <stdlib.h>
#include <string.h>

static fb_sparse_mat_t *make_diag_s(float diag_value) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(3 * sizeof(int));
    float *values = (float *)malloc(3 * sizeof(float));
    if (!row_ptr || !col_ind || !values) {
        free(row_ptr);
        free(col_ind);
        free(values);
        return NULL;
    }

    int rp[4] = {0, 1, 2, 3};
    int ci[3] = {0, 1, 2};
    float vs[3] = {diag_value, diag_value, diag_value};
    memcpy(row_ptr, rp, sizeof(rp));
    memcpy(col_ind, ci, sizeof(ci));
    memcpy(values, vs, sizeof(vs));

    fb_sparse_mat_t *mat = NULL;
    fb_sparse_s_create_csr(&mat, 3, 3, 3, row_ptr, col_ind, values);
    return mat;
}

static void test_fb_sparse_get_size_reports_dimensions(void) {
    TEST_CASE("fb_sparse_get_size reports matrix dimensions");

    fb_sparse_mat_t *mat = make_diag_s(1.0F);
    int rows = 0;
    int cols = 0;
    int nnz = 0;

    ASSERT_TRUE(mat != NULL, "fb_sparse_get_size matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_get_size(mat, &rows, &cols, &nnz), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_get_size status");
    ASSERT_EQ_INT(rows, 3, "fb_sparse_get_size rows");
    ASSERT_EQ_INT(cols, 3, "fb_sparse_get_size cols");
    ASSERT_EQ_INT(nnz, 3, "fb_sparse_get_size nnz");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_get_size_rejects_null_outputs(void) {
    TEST_CASE("fb_sparse_get_size rejects NULL outputs");

    fb_sparse_mat_t *mat = make_diag_s(1.0F);
    int rows = 0;
    int cols = 0;
    int nnz = 0;

    ASSERT_TRUE(mat != NULL, "fb_sparse_get_size NULL-output matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_get_size(mat, NULL, &cols, &nnz), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_get_size NULL rows");
    ASSERT_EQ_INT((int)fb_sparse_get_size(mat, &rows, NULL, &nnz), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_get_size NULL cols");
    ASSERT_EQ_INT((int)fb_sparse_get_size(mat, &rows, &cols, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_get_size NULL nnz");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_get_size_basic");
    test_fb_sparse_get_size_reports_dimensions();
    test_fb_sparse_get_size_rejects_null_outputs();
    print_test_summary("fb_sparse_get_size_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
