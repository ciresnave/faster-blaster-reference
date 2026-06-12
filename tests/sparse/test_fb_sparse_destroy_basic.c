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

static void test_fb_sparse_destroy_accepts_null(void) {
    TEST_CASE("fb_sparse_destroy accepts NULL");

    fb_sparse_destroy(NULL);
    ASSERT_TRUE(1, "fb_sparse_destroy NULL did not crash");
}

static void test_fb_sparse_destroy_frees_valid_matrix(void) {
    TEST_CASE("fb_sparse_destroy accepts a valid matrix");

    fb_sparse_mat_t *mat = make_diag_d(2.0);
    ASSERT_TRUE(mat != NULL, "fb_sparse_destroy matrix created");
    if (!mat) {
        return;
    }

    fb_sparse_destroy(mat);
    ASSERT_TRUE(1, "fb_sparse_destroy matrix did not crash");
}

int main(void) {
    TEST_SUITE("fb_sparse_destroy_basic");
    test_fb_sparse_destroy_accepts_null();
    test_fb_sparse_destroy_frees_valid_matrix();
    print_test_summary("fb_sparse_destroy_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
