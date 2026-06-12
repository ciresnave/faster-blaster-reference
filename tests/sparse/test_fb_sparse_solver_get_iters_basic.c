#include "fb_sparse.h"
#include "test_common.h"

static fb_sparse_mat_t *make_sparse_d_diag(void) {
    int row_ind[3] = {0, 1, 2};
    int col_ind[3] = {0, 1, 2};
    double values[3] = {2.0, 2.0, 2.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_d_create_coo(&mat, 3, 3, 3, row_ind, col_ind, values);
    return status == FB_STATUS_SUCCESS ? mat : NULL;
}

static void test_fb_sparse_solver_get_iters_reports_iterations(void) {
    TEST_CASE("fb_sparse_solver_get_iters reports iterations after solve");

    fb_sparse_mat_t *a = make_sparse_d_diag();
    fb_sparse_solver_ctx_t *ctx = NULL;
    double x[3] = {0.0, 0.0, 0.0};
    double b[3] = {2.0, 2.0, 2.0};
    int iters = 0;

    ASSERT_TRUE(a != NULL, "fb_sparse_solver_get_iters matrix created");
    if (!a) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_solver_init(&ctx, a, 0), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_get_iters init");
    ASSERT_EQ_INT((int)fb_sparse_solver_solve(ctx, x, b), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_get_iters solve");
    ASSERT_EQ_INT((int)fb_sparse_solver_get_iters(ctx, &iters), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_get_iters status");
    ASSERT_TRUE(iters > 0, "fb_sparse_solver_get_iters positive");
    ASSERT_EQ_INT((int)fb_sparse_solver_destroy(ctx), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_get_iters destroy");
    fb_sparse_destroy(a);
}

static void test_fb_sparse_solver_get_iters_rejects_null_output(void) {
    TEST_CASE("fb_sparse_solver_get_iters rejects NULL output");

    fb_sparse_mat_t *a = make_sparse_d_diag();
    fb_sparse_solver_ctx_t *ctx = NULL;

    ASSERT_TRUE(a != NULL, "fb_sparse_solver_get_iters invalid matrix created");
    if (!a) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_solver_init(&ctx, a, 0), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_get_iters invalid init");
    ASSERT_EQ_INT((int)fb_sparse_solver_get_iters(ctx, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_solver_get_iters NULL output");
    ASSERT_EQ_INT((int)fb_sparse_solver_destroy(ctx), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_get_iters invalid destroy");
    fb_sparse_destroy(a);
}

int main(void) {
    TEST_SUITE("fb_sparse_solver_get_iters_basic");
    test_fb_sparse_solver_get_iters_reports_iterations();
    test_fb_sparse_solver_get_iters_rejects_null_output();
    print_test_summary("fb_sparse_solver_get_iters_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
