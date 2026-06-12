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

static void test_fb_sparse_precond_apply_s_scales_by_diagonal(void) {
    TEST_CASE("fb_sparse_precond_apply_s scales by diagonal with zero fallback");

    fb_sparse_mat_t *mat = make_sparse_s_diag_zero();
    float x[2] = {4.0F, 5.0F};
    float y[2] = {0.0F, 0.0F};

    ASSERT_TRUE(mat != NULL, "fb_sparse_precond_apply_s matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_precond_apply_s(mat, x, y), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_precond_apply_s status");
    ASSERT_EQ_FLT(y[0], 2.0F, 1e-6F, "fb_sparse_precond_apply_s y[0]");
    ASSERT_EQ_FLT(y[1], 5.0F, 1e-6F, "fb_sparse_precond_apply_s y[1]");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_precond_apply_s_rejects_null_input(void) {
    TEST_CASE("fb_sparse_precond_apply_s rejects NULL input");

    fb_sparse_mat_t *mat = make_sparse_s_diag_zero();
    float y[2] = {7.0F, -3.0F};
    float original[2] = {7.0F, -3.0F};

    ASSERT_TRUE(mat != NULL, "fb_sparse_precond_apply_s invalid matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_precond_apply_s(mat, NULL, y), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_precond_apply_s NULL input");
    ASSERT_EQ_FLT(y[0], original[0], 1e-6F, "fb_sparse_precond_apply_s unchanged[0]");
    ASSERT_EQ_FLT(y[1], original[1], 1e-6F, "fb_sparse_precond_apply_s unchanged[1]");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_precond_apply_s_basic");
    test_fb_sparse_precond_apply_s_scales_by_diagonal();
    test_fb_sparse_precond_apply_s_rejects_null_input();
    print_test_summary("fb_sparse_precond_apply_s_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
