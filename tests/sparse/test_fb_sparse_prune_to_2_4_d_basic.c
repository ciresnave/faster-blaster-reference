#include "fb_sparse.h"
#include "test_common.h"

#include <stdlib.h>
#include <string.h>

static fb_sparse_mat_t *make_row_d(void) {
    int *row_ptr = (int *)malloc(2 * sizeof(int));
    int *col_ind = (int *)malloc(4 * sizeof(int));
    double *values = (double *)malloc(4 * sizeof(double));
    if (!row_ptr || !col_ind || !values) {
        free(row_ptr);
        free(col_ind);
        free(values);
        return NULL;
    }

    int rp[2] = {0, 4};
    int ci[4] = {0, 1, 2, 3};
    double vs[4] = {1.0, 4.0, 2.0, 3.0};
    memcpy(row_ptr, rp, sizeof(rp));
    memcpy(col_ind, ci, sizeof(ci));
    memcpy(values, vs, sizeof(vs));

    fb_sparse_mat_t *mat = NULL;
    fb_sparse_d_create_csr(&mat, 1, 4, 4, row_ptr, col_ind, values);
    return mat;
}

static void test_fb_sparse_prune_to_2_4_d_keeps_largest_two_values(void) {
    TEST_CASE("fb_sparse_prune_to_2_4_d keeps the largest two values per group");

    fb_sparse_mat_t *src = make_row_d();
    fb_sparse_mat_t *dst = NULL;
    int rows = 0;
    int cols = 0;
    int nnz = 0;
    int *row_ptr = NULL;
    int *col_ind = NULL;
    double *values = NULL;

    ASSERT_TRUE(src != NULL, "fb_sparse_prune_to_2_4_d source created");
    if (!src) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_prune_to_2_4_d(&dst, src), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_prune_to_2_4_d status");
    ASSERT_TRUE(dst != NULL, "fb_sparse_prune_to_2_4_d output created");
    ASSERT_EQ_INT((int)fb_sparse_export_csr_d(dst, &rows, &cols, &nnz, &row_ptr, &col_ind, &values),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_prune_to_2_4_d export");
    ASSERT_EQ_DBL(values[0], 0.0, 1.0e-12, "fb_sparse_prune_to_2_4_d pruned value[0]");
    ASSERT_EQ_DBL(values[1], 4.0, 1.0e-12, "fb_sparse_prune_to_2_4_d kept value[1]");
    ASSERT_EQ_DBL(values[2], 0.0, 1.0e-12, "fb_sparse_prune_to_2_4_d pruned value[2]");
    ASSERT_EQ_DBL(values[3], 3.0, 1.0e-12, "fb_sparse_prune_to_2_4_d kept value[3]");
    fb_sparse_destroy(dst);
    fb_sparse_destroy(src);
}

static void test_fb_sparse_prune_to_2_4_d_rejects_null_input(void) {
    TEST_CASE("fb_sparse_prune_to_2_4_d rejects NULL input");

    fb_sparse_mat_t *dst = NULL;
    ASSERT_EQ_INT((int)fb_sparse_prune_to_2_4_d(&dst, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_prune_to_2_4_d NULL input");
}

int main(void) {
    TEST_SUITE("fb_sparse_prune_to_2_4_d_basic");
    test_fb_sparse_prune_to_2_4_d_keeps_largest_two_values();
    test_fb_sparse_prune_to_2_4_d_rejects_null_input();
    print_test_summary("fb_sparse_prune_to_2_4_d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
