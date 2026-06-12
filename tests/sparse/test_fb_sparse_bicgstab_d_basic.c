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

static void test_fb_sparse_bicgstab_d_solves_double_system(void) {
    TEST_CASE("fb_sparse_bicgstab_d solves a trivial double system");

    fb_sparse_mat_t *mat = make_diag_d(4.0);
    double x[3] = {0.0, 0.0, 0.0};
    const double b[3] = {4.0, 4.0, 4.0};
    int iters = 0;
    double resid = 0.0;

    ASSERT_TRUE(mat != NULL, "fb_sparse_bicgstab_d matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_bicgstab_d(mat, 3, x, b, 100, 1e-12, &iters, &resid), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_bicgstab_d status");
    ASSERT_EQ_DBL(x[0], 1.0, 1e-8, "fb_sparse_bicgstab_d x[0]");
    ASSERT_EQ_DBL(x[1], 1.0, 1e-8, "fb_sparse_bicgstab_d x[1]");
    ASSERT_EQ_DBL(x[2], 1.0, 1e-8, "fb_sparse_bicgstab_d x[2]");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_bicgstab_d_rejects_null_matrix(void) {
    TEST_CASE("fb_sparse_bicgstab_d rejects NULL matrix");

    double x[1] = {0.0};
    const double b[1] = {1.0};
    ASSERT_EQ_INT((int)fb_sparse_bicgstab_d(NULL, 1, x, b, 10, 1e-6, NULL, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_bicgstab_d NULL matrix");
}

int main(void) {
    TEST_SUITE("fb_sparse_bicgstab_d_basic");
    test_fb_sparse_bicgstab_d_solves_double_system();
    test_fb_sparse_bicgstab_d_rejects_null_matrix();
    print_test_summary("fb_sparse_bicgstab_d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
