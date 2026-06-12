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

static void test_fb_sparse_solver_set_maxiter_accepts_valid_context(void) {
    TEST_CASE("fb_sparse_solver_set_maxiter accepts a valid context");

    fb_sparse_mat_t *a = make_sparse_d_diag();
    fb_sparse_solver_ctx_t *ctx = NULL;

    ASSERT_TRUE(a != NULL, "fb_sparse_solver_set_maxiter matrix created");
    if (!a) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_solver_init(&ctx, a, 0), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_set_maxiter init");
    ASSERT_EQ_INT((int)fb_sparse_solver_set_maxiter(ctx, 0), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_set_maxiter status");
    ASSERT_EQ_INT((int)fb_sparse_solver_destroy(ctx), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_set_maxiter destroy");
    fb_sparse_destroy(a);
}

static void test_fb_sparse_solver_set_maxiter_rejects_null_context(void) {
    TEST_CASE("fb_sparse_solver_set_maxiter rejects NULL context");

    ASSERT_EQ_INT((int)fb_sparse_solver_set_maxiter(NULL, 5), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_solver_set_maxiter NULL context");
}

int main(void) {
    TEST_SUITE("fb_sparse_solver_set_maxiter_basic");
    test_fb_sparse_solver_set_maxiter_accepts_valid_context();
    test_fb_sparse_solver_set_maxiter_rejects_null_context();
    print_test_summary("fb_sparse_solver_set_maxiter_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
