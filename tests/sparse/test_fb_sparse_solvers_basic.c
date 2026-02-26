/*
 * test_fb_sparse_solvers_basic.c — Iterative solver and solver-API tests
 *
 * Covers: cg, bicg, bicgstab, gmres, fgmres, minres, qmr, tfqmr,
 *         solver_init, solver_set_tol, solver_set_maxiter, solver_set_precond,
 *         solver_solve, solver_get_iters, solver_get_residual, solver_destroy
 *
 * Test system: 3x3 diagonal A = diag(2,2,2), b = [2,2,2], solution x = [1,1,1]
 */
#include "fb_sparse.h"
#include "test_common.h"
#include "complex_math_builtins.h"

#include <stdlib.h>
#include <string.h>

/* Build 3x3 diagonal sparse matrix A = diag(2, 2, 2) in CSR (float)
 * Uses heap-allocated arrays so the matrix is valid after the function returns.
 */
static fb_sparse_mat_t *make_3x3_diag_s(float diag_val) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(3 * sizeof(int));
    float *values = (float *)malloc(3 * sizeof(float));
    if (!row_ptr || !col_ind || !values) { free(row_ptr); free(col_ind); free(values); return NULL; }
    int rp[4] = {0, 1, 2, 3};
    int ci[3] = {0, 1, 2};
    float vs[3] = {diag_val, diag_val, diag_val};
    memcpy(row_ptr, rp, 4 * sizeof(int));
    memcpy(col_ind, ci, 3 * sizeof(int));
    memcpy(values,  vs, 3 * sizeof(float));
    fb_sparse_mat_t *mat = NULL;
    fb_sparse_s_create_csr(&mat, 3, 3, 3, row_ptr, col_ind, values);
    return mat;
}

static fb_sparse_mat_t *make_3x3_diag_d(double diag_val) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(3 * sizeof(int));
    double *values = (double *)malloc(3 * sizeof(double));
    if (!row_ptr || !col_ind || !values) { free(row_ptr); free(col_ind); free(values); return NULL; }
    int rp[4] = {0, 1, 2, 3};
    int ci[3] = {0, 1, 2};
    double vs[3] = {diag_val, diag_val, diag_val};
    memcpy(row_ptr, rp, 4 * sizeof(int));
    memcpy(col_ind, ci, 3 * sizeof(int));
    memcpy(values,  vs, 3 * sizeof(double));
    fb_sparse_mat_t *mat = NULL;
    fb_sparse_d_create_csr(&mat, 3, 3, 3, row_ptr, col_ind, values);
    return mat;
}

static void check_solution_s(const float *x, int n, float expected, const char *label) {
    for (int i = 0; i < n; ++i) {
        ASSERT_EQ_FLT(x[i], expected, 1e-4f, label);
    }
}

static void check_solution_d(const double *x, int n, double expected, const char *label) {
    for (int i = 0; i < n; ++i) {
        ASSERT_EQ_DBL(x[i], expected, 1e-8, label);
    }
}

int main(void) {
    printf("=== fb_sparse iterative solver tests ===\n");

    /* --- CG --- */
    {
        fb_sparse_mat_t *A = make_3x3_diag_s(2.0f);
        float x[3] = {0.0f, 0.0f, 0.0f};
        const float b[3] = {2.0f, 2.0f, 2.0f};
        int iters = 0;
        float resid = 0.0f;
        fb_status_t st = fb_sparse_cg_s(A, 3, x, b, 100, 1e-8f, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "cg_s status");
        check_solution_s(x, 3, 1.0f, "cg_s solution");
        fb_sparse_destroy(A);
    }
    {
        fb_sparse_mat_t *A = make_3x3_diag_d(2.0);
        double x[3] = {0.0, 0.0, 0.0};
        const double b[3] = {2.0, 2.0, 2.0};
        int iters = 0;
        double resid = 0.0;
        fb_status_t st = fb_sparse_cg_d(A, 3, x, b, 100, 1e-12, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "cg_d status");
        check_solution_d(x, 3, 1.0, "cg_d solution");
        fb_sparse_destroy(A);
    }

    /* --- BiCG --- */
    {
        fb_sparse_mat_t *A = make_3x3_diag_s(3.0f);
        float x[3] = {0.0f, 0.0f, 0.0f};
        const float b[3] = {3.0f, 3.0f, 3.0f};
        int iters = 0;
        float resid = 0.0f;
        fb_status_t st = fb_sparse_bicg_s(A, 3, x, b, 100, 1e-8f, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "bicg_s status");
        check_solution_s(x, 3, 1.0f, "bicg_s solution");
        fb_sparse_destroy(A);
    }
    {
        fb_sparse_mat_t *A = make_3x3_diag_d(3.0);
        double x[3] = {0.0, 0.0, 0.0};
        const double b[3] = {3.0, 3.0, 3.0};
        int iters = 0;
        double resid = 0.0;
        fb_status_t st = fb_sparse_bicg_d(A, 3, x, b, 100, 1e-12, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "bicg_d status");
        check_solution_d(x, 3, 1.0, "bicg_d solution");
        fb_sparse_destroy(A);
    }

    /* --- BiCGSTAB --- */
    {
        fb_sparse_mat_t *A = make_3x3_diag_s(4.0f);
        float x[3] = {0.0f, 0.0f, 0.0f};
        const float b[3] = {4.0f, 4.0f, 4.0f};
        int iters = 0;
        float resid = 0.0f;
        fb_status_t st = fb_sparse_bicgstab_s(A, 3, x, b, 100, 1e-8f, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "bicgstab_s status");
        check_solution_s(x, 3, 1.0f, "bicgstab_s solution");
        fb_sparse_destroy(A);
    }
    {
        fb_sparse_mat_t *A = make_3x3_diag_d(4.0);
        double x[3] = {0.0, 0.0, 0.0};
        const double b[3] = {4.0, 4.0, 4.0};
        int iters = 0;
        double resid = 0.0;
        fb_status_t st = fb_sparse_bicgstab_d(A, 3, x, b, 100, 1e-12, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "bicgstab_d status");
        check_solution_d(x, 3, 1.0, "bicgstab_d solution");
        fb_sparse_destroy(A);
    }

    /* --- GMRES --- */
    {
        fb_sparse_mat_t *A = make_3x3_diag_s(2.0f);
        float x[3] = {0.0f, 0.0f, 0.0f};
        const float b[3] = {2.0f, 2.0f, 2.0f};
        int iters = 0;
        float resid = 0.0f;
        fb_status_t st = fb_sparse_gmres_s(A, 3, 10, x, b, 100, 1e-8f, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "gmres_s status");
        check_solution_s(x, 3, 1.0f, "gmres_s solution");
        fb_sparse_destroy(A);
    }
    {
        fb_sparse_mat_t *A = make_3x3_diag_d(2.0);
        double x[3] = {0.0, 0.0, 0.0};
        const double b[3] = {2.0, 2.0, 2.0};
        int iters = 0;
        double resid = 0.0;
        fb_status_t st = fb_sparse_gmres_d(A, 3, 10, x, b, 100, 1e-12, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "gmres_d status");
        check_solution_d(x, 3, 1.0, "gmres_d solution");
        fb_sparse_destroy(A);
    }

    /* --- FGMRES (delegates to GMRES) --- */
    {
        fb_sparse_mat_t *A = make_3x3_diag_s(2.0f);
        float x[3] = {0.0f, 0.0f, 0.0f};
        const float b[3] = {2.0f, 2.0f, 2.0f};
        int iters = 0;
        float resid = 0.0f;
        fb_status_t st = fb_sparse_fgmres_s(A, 3, 10, x, b, 100, 1e-8f, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fgmres_s status");
        check_solution_s(x, 3, 1.0f, "fgmres_s solution");
        fb_sparse_destroy(A);
    }
    {
        fb_sparse_mat_t *A = make_3x3_diag_d(2.0);
        double x[3] = {0.0, 0.0, 0.0};
        const double b[3] = {2.0, 2.0, 2.0};
        int iters = 0;
        double resid = 0.0;
        fb_status_t st = fb_sparse_fgmres_d(A, 3, 10, x, b, 100, 1e-12, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fgmres_d status");
        check_solution_d(x, 3, 1.0, "fgmres_d solution");
        fb_sparse_destroy(A);
    }

    /* --- MINRES --- */
    {
        fb_sparse_mat_t *A = make_3x3_diag_s(2.0f);
        float x[3] = {0.0f, 0.0f, 0.0f};
        const float b[3] = {2.0f, 2.0f, 2.0f};
        int iters = 0;
        float resid = 0.0f;
        fb_status_t st = fb_sparse_minres_s(A, 3, x, b, 100, 1e-8f, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "minres_s status");
        check_solution_s(x, 3, 1.0f, "minres_s solution");
        fb_sparse_destroy(A);
    }
    {
        fb_sparse_mat_t *A = make_3x3_diag_d(2.0);
        double x[3] = {0.0, 0.0, 0.0};
        const double b[3] = {2.0, 2.0, 2.0};
        int iters = 0;
        double resid = 0.0;
        fb_status_t st = fb_sparse_minres_d(A, 3, x, b, 100, 1e-12, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "minres_d status");
        check_solution_d(x, 3, 1.0, "minres_d solution");
        fb_sparse_destroy(A);
    }

    /* --- QMR --- */
    {
        fb_sparse_mat_t *A = make_3x3_diag_s(2.0f);
        float x[3] = {0.0f, 0.0f, 0.0f};
        const float b[3] = {2.0f, 2.0f, 2.0f};
        int iters = 0;
        float resid = 0.0f;
        fb_status_t st = fb_sparse_qmr_s(A, 3, x, b, 100, 1e-8f, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "qmr_s status");
        check_solution_s(x, 3, 1.0f, "qmr_s solution");
        fb_sparse_destroy(A);
    }
    {
        fb_sparse_mat_t *A = make_3x3_diag_d(2.0);
        double x[3] = {0.0, 0.0, 0.0};
        const double b[3] = {2.0, 2.0, 2.0};
        int iters = 0;
        double resid = 0.0;
        fb_status_t st = fb_sparse_qmr_d(A, 3, x, b, 100, 1e-12, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "qmr_d status");
        check_solution_d(x, 3, 1.0, "qmr_d solution");
        fb_sparse_destroy(A);
    }

    /* --- TFQMR --- */
    {
        fb_sparse_mat_t *A = make_3x3_diag_s(2.0f);
        float x[3] = {0.0f, 0.0f, 0.0f};
        const float b[3] = {2.0f, 2.0f, 2.0f};
        int iters = 0;
        float resid = 0.0f;
        fb_status_t st = fb_sparse_tfqmr_s(A, 3, x, b, 100, 1e-8f, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "tfqmr_s status");
        check_solution_s(x, 3, 1.0f, "tfqmr_s solution");
        fb_sparse_destroy(A);
    }
    {
        fb_sparse_mat_t *A = make_3x3_diag_d(2.0);
        double x[3] = {0.0, 0.0, 0.0};
        const double b[3] = {2.0, 2.0, 2.0};
        int iters = 0;
        double resid = 0.0;
        fb_status_t st = fb_sparse_tfqmr_d(A, 3, x, b, 100, 1e-12, &iters, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "tfqmr_d status");
        check_solution_d(x, 3, 1.0, "tfqmr_d solution");
        fb_sparse_destroy(A);
    }

    /* --- Solver Object API --- */
    {
        fb_sparse_mat_t *A = make_3x3_diag_d(2.0);
        fb_sparse_solver_ctx_t *ctx = NULL;
        fb_status_t st;

        st = fb_sparse_solver_init(&ctx, A, 0 /* CG */);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "solver_init");
        ASSERT_TRUE(ctx != NULL, "solver ctx non-null");

        st = fb_sparse_solver_set_tol(ctx, 1e-10);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "solver_set_tol");

        st = fb_sparse_solver_set_maxiter(ctx, 200);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "solver_set_maxiter");

        st = fb_sparse_solver_set_precond(ctx, NULL, 0);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "solver_set_precond");

        double x[3] = {0.0, 0.0, 0.0};
        const double b[3] = {2.0, 2.0, 2.0};
        st = fb_sparse_solver_solve(ctx, x, b);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "solver_solve");
        check_solution_d(x, 3, 1.0, "solver API solution");

        int iters = 0;
        st = fb_sparse_solver_get_iters(ctx, &iters);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "solver_get_iters");
        ASSERT_TRUE(iters > 0, "solver_get_iters > 0");

        double resid = 0.0;
        st = fb_sparse_solver_get_residual(ctx, &resid);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "solver_get_residual");

        st = fb_sparse_solver_destroy(ctx);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "solver_destroy");

        fb_sparse_destroy(A);
    }

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
