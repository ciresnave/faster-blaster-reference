#include "fb_sparse.h"
#include "test_common.h"

static fb_sparse_mat_t *make_sparse_d_diag_zero(void) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    double values[2] = {2.0, 0.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_d_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return status == FB_STATUS_SUCCESS ? mat : NULL;
}

static void test_fb_sparse_precond_apply_d_scales_by_diagonal(void) {
    TEST_CASE("fb_sparse_precond_apply_d scales by diagonal with zero fallback");

    fb_sparse_mat_t *mat = make_sparse_d_diag_zero();
    double x[2] = {4.0, 5.0};
    double y[2] = {0.0, 0.0};

    ASSERT_TRUE(mat != NULL, "fb_sparse_precond_apply_d matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_precond_apply_d(mat, x, y), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_precond_apply_d status");
    ASSERT_EQ_DBL(y[0], 2.0, 1e-12, "fb_sparse_precond_apply_d y[0]");
    ASSERT_EQ_DBL(y[1], 5.0, 1e-12, "fb_sparse_precond_apply_d y[1]");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_precond_apply_d_rejects_null_output(void) {
    TEST_CASE("fb_sparse_precond_apply_d rejects NULL output");

    fb_sparse_mat_t *mat = make_sparse_d_diag_zero();
    double x[2] = {4.0, 5.0};

    ASSERT_TRUE(mat != NULL, "fb_sparse_precond_apply_d invalid matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_precond_apply_d(mat, x, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_precond_apply_d NULL output");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_precond_apply_d_basic");
    test_fb_sparse_precond_apply_d_scales_by_diagonal();
    test_fb_sparse_precond_apply_d_rejects_null_output();
    print_test_summary("fb_sparse_precond_apply_d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
