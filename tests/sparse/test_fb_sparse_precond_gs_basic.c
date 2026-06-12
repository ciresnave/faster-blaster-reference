#include "fb_sparse.h"
#include "test_common.h"

static fb_sparse_mat_t *make_sparse_s_diag_zero(void) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    float values[2] = {2.0F, 0.0F};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_s_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return status == FB_STATUS_SUCCESS ? mat : NULL;
}

static void test_fb_sparse_precond_gs_matches_generic_apply(void) {
    TEST_CASE("fb_sparse_precond_gs matches generic apply");

    fb_sparse_mat_t *mat = make_sparse_s_diag_zero();
    float x[2] = {4.0F, 5.0F};
    float y[2] = {0.0F, 0.0F};

    ASSERT_TRUE(mat != NULL, "fb_sparse_precond_gs matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_precond_gs(mat, x, y), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_precond_gs status");
    ASSERT_EQ_FLT(y[0], 2.0F, 1e-6F, "fb_sparse_precond_gs y[0]");
    ASSERT_EQ_FLT(y[1], 5.0F, 1e-6F, "fb_sparse_precond_gs y[1]");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_precond_gs_rejects_null_output(void) {
    TEST_CASE("fb_sparse_precond_gs rejects NULL output");

    fb_sparse_mat_t *mat = make_sparse_s_diag_zero();
    float x[2] = {4.0F, 5.0F};

    ASSERT_TRUE(mat != NULL, "fb_sparse_precond_gs invalid matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_precond_gs(mat, x, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_precond_gs NULL output");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_precond_gs_basic");
    test_fb_sparse_precond_gs_matches_generic_apply();
    test_fb_sparse_precond_gs_rejects_null_output();
    print_test_summary("fb_sparse_precond_gs_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
