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

static void test_fb_sparse_solver_solve_computes_solution(void) {
    TEST_CASE("fb_sparse_solver_solve computes the solution");

    fb_sparse_mat_t *a = make_sparse_d_diag();
    fb_sparse_solver_ctx_t *ctx = NULL;
    double x[3] = {0.0, 0.0, 0.0};
    double b[3] = {2.0, 2.0, 2.0};

    ASSERT_TRUE(a != NULL, "fb_sparse_solver_solve matrix created");
    if (!a) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_solver_init(&ctx, a, 0), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_solve init");
    ASSERT_EQ_INT((int)fb_sparse_solver_set_tol(ctx, 1e-10), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_solve tol");
    ASSERT_EQ_INT((int)fb_sparse_solver_set_maxiter(ctx, 200), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_solve maxiter");
    ASSERT_EQ_INT((int)fb_sparse_solver_solve(ctx, x, b), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_solve status");
    ASSERT_EQ_DBL(x[0], 1.0, 1e-8, "fb_sparse_solver_solve x[0]");
    ASSERT_EQ_DBL(x[1], 1.0, 1e-8, "fb_sparse_solver_solve x[1]");
    ASSERT_EQ_DBL(x[2], 1.0, 1e-8, "fb_sparse_solver_solve x[2]");
    ASSERT_EQ_INT((int)fb_sparse_solver_destroy(ctx), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_solve destroy");
    fb_sparse_destroy(a);
}

static void test_fb_sparse_solver_solve_rejects_null_rhs(void) {
    TEST_CASE("fb_sparse_solver_solve rejects NULL RHS");

    fb_sparse_mat_t *a = make_sparse_d_diag();
    fb_sparse_solver_ctx_t *ctx = NULL;
    double x[3] = {3.0, -1.0, 2.0};
    double original[3] = {3.0, -1.0, 2.0};

    ASSERT_TRUE(a != NULL, "fb_sparse_solver_solve invalid matrix created");
    if (!a) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_solver_init(&ctx, a, 0), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_solve invalid init");
    ASSERT_EQ_INT((int)fb_sparse_solver_solve(ctx, x, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_solver_solve NULL RHS");
    ASSERT_EQ_DBL(x[0], original[0], 1e-12, "fb_sparse_solver_solve unchanged[0]");
    ASSERT_EQ_DBL(x[1], original[1], 1e-12, "fb_sparse_solver_solve unchanged[1]");
    ASSERT_EQ_DBL(x[2], original[2], 1e-12, "fb_sparse_solver_solve unchanged[2]");
    ASSERT_EQ_INT((int)fb_sparse_solver_destroy(ctx), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_solver_solve invalid destroy");
    fb_sparse_destroy(a);
}

int main(void) {
    TEST_SUITE("fb_sparse_solver_solve_basic");
    test_fb_sparse_solver_solve_computes_solution();
    test_fb_sparse_solver_solve_rejects_null_rhs();
    print_test_summary("fb_sparse_solver_solve_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
