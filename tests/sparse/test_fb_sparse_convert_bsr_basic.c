#include "fb_sparse.h"
#include "test_common.h"

#include <stdlib.h>
#include <string.h>

static fb_sparse_mat_t *make_diag_d(double diag_value) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(3 * sizeof(int));
    double *values = (double *)malloc(3 * sizeof(double));
    if (!row_ptr || !col_ind || !values) {
        free(row_ptr);
        free(col_ind);
        free(values);
        return NULL;
    }

    int rp[4] = {0, 1, 2, 3};
    int ci[3] = {0, 1, 2};
    double vs[3] = {diag_value, diag_value, diag_value};
    memcpy(row_ptr, rp, sizeof(rp));
    memcpy(col_ind, ci, sizeof(ci));
    memcpy(values, vs, sizeof(vs));

    fb_sparse_mat_t *mat = NULL;
    fb_sparse_d_create_csr(&mat, 3, 3, 3, row_ptr, col_ind, values);
    return mat;
}

static void test_fb_sparse_convert_bsr_copies_matrix(void) {
    TEST_CASE("fb_sparse_convert_bsr copies a matrix");

    fb_sparse_mat_t *src = make_diag_d(2.0);
    fb_sparse_mat_t *dst = NULL;
    int rows = 0;
    int cols = 0;
    int nnz = 0;

    ASSERT_TRUE(src != NULL, "fb_sparse_convert_bsr source created");
    if (!src) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_convert_bsr(&dst, src, 2), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_convert_bsr status");
    ASSERT_TRUE(dst != NULL, "fb_sparse_convert_bsr output created");
    ASSERT_TRUE(dst != src, "fb_sparse_convert_bsr output distinct");
    ASSERT_EQ_INT((int)fb_sparse_get_size(dst, &rows, &cols, &nnz), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_convert_bsr get_size");
    ASSERT_EQ_INT(rows, 3, "fb_sparse_convert_bsr rows");
    ASSERT_EQ_INT(cols, 3, "fb_sparse_convert_bsr cols");
    ASSERT_EQ_INT(nnz, 3, "fb_sparse_convert_bsr nnz");
    fb_sparse_destroy(dst);
    fb_sparse_destroy(src);
}

static void test_fb_sparse_convert_bsr_rejects_null_source(void) {
    TEST_CASE("fb_sparse_convert_bsr rejects NULL source");

    fb_sparse_mat_t *dst = NULL;
    ASSERT_EQ_INT((int)fb_sparse_convert_bsr(&dst, NULL, 2), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_convert_bsr NULL source");
}

int main(void) {
    TEST_SUITE("fb_sparse_convert_bsr_basic");
    test_fb_sparse_convert_bsr_copies_matrix();
    test_fb_sparse_convert_bsr_rejects_null_source();
    print_test_summary("fb_sparse_convert_bsr_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
