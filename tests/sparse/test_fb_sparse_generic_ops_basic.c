#include "fb_sparse.h"
#include "test_common.h"

#include <stdlib.h>
#include <string.h>

static fb_sparse_mat_t *make_diag_s(float diag_value) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(3 * sizeof(int));
    float *values = (float *)malloc(3 * sizeof(float));
    if (!row_ptr || !col_ind || !values) {
        free(row_ptr);
        free(col_ind);
        free(values);
        return NULL;
    }
    int rp[4] = {0, 1, 2, 3};
    int ci[3] = {0, 1, 2};
    float vs[3] = {diag_value, diag_value, diag_value};
    memcpy(row_ptr, rp, sizeof(rp));
    memcpy(col_ind, ci, sizeof(ci));
    memcpy(values, vs, sizeof(vs));

    fb_sparse_mat_t *mat = NULL;
    fb_sparse_s_create_csr(&mat, 3, 3, 3, row_ptr, col_ind, values);
    return mat;
}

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

static fb_sparse_mat_t *make_diag_c(float _Complex diag_value) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(3 * sizeof(int));
    float _Complex *values = (float _Complex *)malloc(3 * sizeof(float _Complex));
    if (!row_ptr || !col_ind || !values) {
        free(row_ptr);
        free(col_ind);
        free(values);
        return NULL;
    }
    int rp[4] = {0, 1, 2, 3};
    int ci[3] = {0, 1, 2};
    float _Complex vs[3] = {diag_value, diag_value, diag_value};
    memcpy(row_ptr, rp, sizeof(rp));
    memcpy(col_ind, ci, sizeof(ci));
    memcpy(values, vs, sizeof(vs));

    fb_sparse_mat_t *mat = NULL;
    fb_sparse_c_create_csr(&mat, 3, 3, 3, row_ptr, col_ind, values);
    return mat;
}

static fb_sparse_mat_t *make_lower_tri_s(void) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(6 * sizeof(int));
    float *values = (float *)malloc(6 * sizeof(float));
    if (!row_ptr || !col_ind || !values) {
        free(row_ptr);
        free(col_ind);
        free(values);
        return NULL;
    }
    int rp[4] = {0, 1, 3, 6};
    int ci[6] = {0, 0, 1, 0, 1, 2};
    float vs[6] = {1.0f, 2.0f, 1.0f, 3.0f, 2.0f, 1.0f};
    memcpy(row_ptr, rp, sizeof(rp));
    memcpy(col_ind, ci, sizeof(ci));
    memcpy(values, vs, sizeof(vs));

    fb_sparse_mat_t *mat = NULL;
    fb_sparse_s_create_csr(&mat, 3, 3, 6, row_ptr, col_ind, values);
    return mat;
}

static void test_fb_sparse_add(void) {
    fb_sparse_mat_t *A = make_diag_s(1.0f);
    fb_sparse_mat_t *B = make_diag_s(2.0f);
    fb_sparse_mat_t *C = NULL;
    float alpha = 1.0f;
    float beta = 1.0f;
    fb_status_t status = fb_sparse_add(&C, &alpha, A, &beta, B);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_add status");
    ASSERT_TRUE(C != NULL, "fb_sparse_add output non-null");
    fb_sparse_destroy(A);
    fb_sparse_destroy(B);
    fb_sparse_destroy(C);
}

static void test_fb_sparse_bicg(void) {
    fb_sparse_mat_t *A = make_diag_d(2.0);
    double x[3] = {0.0, 0.0, 0.0};
    const double b[3] = {2.0, 2.0, 2.0};
    int iters = 0;
    double resid = 0.0;
    fb_status_t status = fb_sparse_bicg(A, 3, x, b, 100, 1e-10, &iters, &resid);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_bicg status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_bicgstab(void) {
    fb_sparse_mat_t *A = make_diag_d(2.0);
    double x[3] = {0.0, 0.0, 0.0};
    const double b[3] = {2.0, 2.0, 2.0};
    int iters = 0;
    double resid = 0.0;
    fb_status_t status = fb_sparse_bicgstab(A, 3, x, b, 100, 1e-10, &iters, &resid);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_bicgstab status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_cg(void) {
    fb_sparse_mat_t *A = make_diag_d(2.0);
    double x[3] = {0.0, 0.0, 0.0};
    const double b[3] = {2.0, 2.0, 2.0};
    int iters = 0;
    double resid = 0.0;
    fb_status_t status = fb_sparse_cg(A, 3, x, b, 100, 1e-10, &iters, &resid);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_cg status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_create_bsr(void) {
    int *row_ptr = (int *)malloc(3 * sizeof(int));
    int *col_ind = (int *)malloc(2 * sizeof(int));
    float *values = (float *)malloc(2 * sizeof(float));
    fb_sparse_mat_t *mat = NULL;
    row_ptr[0] = 0;
    row_ptr[1] = 1;
    row_ptr[2] = 2;
    col_ind[0] = 0;
    col_ind[1] = 1;
    values[0] = 3.0f;
    values[1] = 5.0f;

    fb_status_t status = fb_sparse_create_bsr(&mat, 0, 2, 2, 2, 1, row_ptr, col_ind, values);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_create_bsr status");
    ASSERT_TRUE(mat != NULL, "fb_sparse_create_bsr output non-null");
    fb_sparse_destroy(mat);
    free(row_ptr);
    free(col_ind);
    free(values);
}

static void test_fb_sparse_create_coo(void) {
    int row_ind[3] = {0, 1, 2};
    int col_ind[3] = {0, 1, 2};
    float values[3] = {1.0f, 1.0f, 1.0f};
    fb_sparse_mat_t *mat = NULL;

    fb_status_t status = fb_sparse_create_coo(&mat, 0, 3, 3, 3, row_ind, col_ind, values);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_create_coo status");
    ASSERT_TRUE(mat != NULL, "fb_sparse_create_coo output non-null");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_create_csc(void) {
    int col_ptr[4] = {0, 1, 2, 3};
    int row_ind[3] = {0, 1, 2};
    float values[3] = {1.0f, 1.0f, 1.0f};
    fb_sparse_mat_t *mat = NULL;

    fb_status_t status = fb_sparse_create_csc(&mat, 0, 3, 3, 3, col_ptr, row_ind, values);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_create_csc status");
    ASSERT_TRUE(mat != NULL, "fb_sparse_create_csc output non-null");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_create_csr(void) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(3 * sizeof(int));
    float *values = (float *)malloc(3 * sizeof(float));
    fb_sparse_mat_t *mat = NULL;
    row_ptr[0] = 0;
    row_ptr[1] = 1;
    row_ptr[2] = 2;
    row_ptr[3] = 3;
    col_ind[0] = 0;
    col_ind[1] = 1;
    col_ind[2] = 2;
    values[0] = 1.0f;
    values[1] = 1.0f;
    values[2] = 1.0f;

    fb_status_t status = fb_sparse_create_csr(&mat, 0, 3, 3, 3, row_ptr, col_ind, values);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_create_csr status");
    ASSERT_TRUE(mat != NULL, "fb_sparse_create_csr output non-null");
    fb_sparse_destroy(mat);
    free(row_ptr);
    free(col_ind);
    free(values);
}

static void test_fb_sparse_fgmres(void) {
    fb_sparse_mat_t *A = make_diag_d(2.0);
    double x[3] = {0.0, 0.0, 0.0};
    const double b[3] = {2.0, 2.0, 2.0};
    int iters = 0;
    double resid = 0.0;
    fb_status_t status = fb_sparse_fgmres(A, 3, 10, x, b, 100, 1e-10, &iters, &resid);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_fgmres status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_gmres(void) {
    fb_sparse_mat_t *A = make_diag_d(2.0);
    double x[3] = {0.0, 0.0, 0.0};
    const double b[3] = {2.0, 2.0, 2.0};
    int iters = 0;
    double resid = 0.0;
    fb_status_t status = fb_sparse_gmres(A, 3, 10, x, b, 100, 1e-10, &iters, &resid);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_gmres status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_hermm(void) {
    fb_sparse_mat_t *A = make_diag_c((float _Complex)1.0f);
    float _Complex alpha = (float _Complex)1.0f;
    float _Complex beta = (float _Complex)0.0f;
    float _Complex B[6] = {(float _Complex)1.0f, (float _Complex)2.0f, (float _Complex)3.0f,
                           (float _Complex)4.0f, (float _Complex)5.0f, (float _Complex)6.0f};
    float _Complex C[6] = {0};
    fb_status_t status = fb_sparse_hermm(A, FB_SPARSE_FILL_LOWER, 2, &alpha, B, 3, &beta, C, 3);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_hermm status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_hermv(void) {
    fb_sparse_mat_t *A = make_diag_c((float _Complex)1.0f);
    float _Complex alpha = (float _Complex)1.0f;
    float _Complex beta = (float _Complex)0.0f;
    float _Complex x[3] = {(float _Complex)1.0f, (float _Complex)2.0f, (float _Complex)3.0f};
    float _Complex y[3] = {0};
    fb_status_t status = fb_sparse_hermv(A, FB_SPARSE_FILL_LOWER, &alpha, x, &beta, y);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_hermv status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_minres(void) {
    fb_sparse_mat_t *A = make_diag_d(2.0);
    double x[3] = {0.0, 0.0, 0.0};
    const double b[3] = {2.0, 2.0, 2.0};
    int iters = 0;
    double resid = 0.0;
    fb_status_t status = fb_sparse_minres(A, 3, x, b, 100, 1e-10, &iters, &resid);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_minres status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_mm(void) {
    fb_sparse_mat_t *A = make_diag_d(1.0);
    double alpha = 1.0;
    double beta = 0.0;
    double B[9] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0};
    double C[9] = {0.0};
    fb_status_t status = fb_sparse_mm(A, FB_SPARSE_NON_TRANSPOSE, 3, &alpha, B, 3, &beta, C, 3);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_mm status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_mv(void) {
    fb_sparse_mat_t *A = make_diag_d(1.0);
    double alpha = 1.0;
    double beta = 0.0;
    double x[3] = {1.0, 2.0, 3.0};
    double y[3] = {0.0, 0.0, 0.0};
    fb_status_t status = fb_sparse_mv(A, FB_SPARSE_NON_TRANSPOSE, &alpha, x, &beta, y);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_mv status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_precond_apply(void) {
    fb_sparse_mat_t *A = make_diag_s(2.0f);
    float x[3] = {2.0f, 4.0f, 6.0f};
    float y[3] = {0.0f, 0.0f, 0.0f};
    fb_status_t status = fb_sparse_precond_apply(A, x, y);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_precond_apply status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_precond_gs(void) {
    fb_sparse_mat_t *A = make_diag_s(2.0f);
    float x[3] = {2.0f, 4.0f, 6.0f};
    float y[3] = {0.0f, 0.0f, 0.0f};
    fb_status_t status = fb_sparse_precond_gs(A, x, y);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_precond_gs status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_precond_ic0_create(void) {
    fb_sparse_mat_t *A = make_diag_d(1.0);
    fb_sparse_mat_t *P = NULL;
    fb_status_t status = fb_sparse_precond_ic0_create(&P, A);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_precond_ic0_create status");
    ASSERT_TRUE(P != NULL, "fb_sparse_precond_ic0_create output non-null");
    fb_sparse_destroy(P);
    fb_sparse_destroy(A);
}

static void test_fb_sparse_precond_ilu0_create(void) {
    fb_sparse_mat_t *A = make_diag_d(1.0);
    fb_sparse_mat_t *P = NULL;
    fb_status_t status = fb_sparse_precond_ilu0_create(&P, A);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_precond_ilu0_create status");
    ASSERT_TRUE(P != NULL, "fb_sparse_precond_ilu0_create output non-null");
    fb_sparse_destroy(P);
    fb_sparse_destroy(A);
}

static void test_fb_sparse_precond_ilup_create(void) {
    fb_sparse_mat_t *A = make_diag_d(1.0);
    fb_sparse_mat_t *P = NULL;
    fb_status_t status = fb_sparse_precond_ilup_create(&P, A, 1);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_precond_ilup_create status");
    ASSERT_TRUE(P != NULL, "fb_sparse_precond_ilup_create output non-null");
    fb_sparse_destroy(P);
    fb_sparse_destroy(A);
}

static void test_fb_sparse_precond_jacobi_create(void) {
    fb_sparse_mat_t *A = make_diag_d(1.0);
    fb_sparse_mat_t *P = NULL;
    fb_status_t status = fb_sparse_precond_jacobi_create(&P, A);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_precond_jacobi_create status");
    ASSERT_TRUE(P != NULL, "fb_sparse_precond_jacobi_create output non-null");
    fb_sparse_destroy(P);
    fb_sparse_destroy(A);
}

static void test_fb_sparse_precond_trsv_lower(void) {
    fb_sparse_mat_t *L = make_lower_tri_s();
    float y[3] = {1.0f, 3.0f, 6.0f};
    float x[3] = {0.0f, 0.0f, 0.0f};
    fb_status_t status = fb_sparse_precond_trsv_lower(L, y, x);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_precond_trsv_lower status");
    fb_sparse_destroy(L);
}

static void test_fb_sparse_prune_to_2_4(void) {
    fb_sparse_mat_t *A = make_diag_s(1.0f);
    fb_sparse_mat_t *P = NULL;
    fb_status_t status = fb_sparse_prune_to_2_4(&P, A);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_prune_to_2_4 status");
    ASSERT_TRUE(P != NULL, "fb_sparse_prune_to_2_4 output non-null");
    fb_sparse_destroy(P);
    fb_sparse_destroy(A);
}

static void test_fb_sparse_qmr(void) {
    fb_sparse_mat_t *A = make_diag_d(2.0);
    double x[3] = {0.0, 0.0, 0.0};
    const double b[3] = {2.0, 2.0, 2.0};
    int iters = 0;
    double resid = 0.0;
    fb_status_t status = fb_sparse_qmr(A, 3, x, b, 100, 1e-10, &iters, &resid);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_qmr status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_symm(void) {
    fb_sparse_mat_t *A = make_diag_s(1.0f);
    float alpha = 1.0f;
    float beta = 0.0f;
    float B[9] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f, 9.0f};
    float C[9] = {0.0f};
    fb_status_t status = fb_sparse_symm(A, FB_SPARSE_FILL_LOWER, 3, &alpha, B, 3, &beta, C, 3);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_symm status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_symv(void) {
    fb_sparse_mat_t *A = make_diag_s(2.0f);
    float alpha = 1.0f;
    float beta = 0.0f;
    float x[3] = {1.0f, 1.0f, 1.0f};
    float y[3] = {0.0f, 0.0f, 0.0f};
    fb_status_t status = fb_sparse_symv(A, FB_SPARSE_FILL_LOWER, &alpha, x, &beta, y);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_symv status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_syr2k(void) {
    fb_sparse_mat_t *A = make_diag_s(1.0f);
    fb_sparse_mat_t *B = make_diag_s(1.0f);
    float alpha = 1.0f;
    float beta = 0.0f;
    float C[9] = {0.0f};
    fb_status_t status = fb_sparse_syr2k(A, B, FB_SPARSE_FILL_LOWER, &alpha, &beta, C, 3);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_syr2k status");
    fb_sparse_destroy(A);
    fb_sparse_destroy(B);
}

static void test_fb_sparse_syrk(void) {
    fb_sparse_mat_t *A = make_diag_s(1.0f);
    float alpha = 1.0f;
    float beta = 0.0f;
    float C[9] = {0.0f};
    fb_status_t status = fb_sparse_syrk(A, FB_SPARSE_FILL_LOWER, FB_SPARSE_NON_TRANSPOSE, &alpha, &beta, C, 3);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_syrk status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_tfqmr(void) {
    fb_sparse_mat_t *A = make_diag_d(2.0);
    double x[3] = {0.0, 0.0, 0.0};
    const double b[3] = {2.0, 2.0, 2.0};
    int iters = 0;
    double resid = 0.0;
    fb_status_t status = fb_sparse_tfqmr(A, 3, x, b, 100, 1e-10, &iters, &resid);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_tfqmr status");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_trsm(void) {
    fb_sparse_mat_t *L = make_lower_tri_s();
    float alpha = 1.0f;
    float B[3] = {1.0f, 3.0f, 6.0f};
    float X[3] = {0.0f, 0.0f, 0.0f};
    fb_status_t status =
        fb_sparse_trsm(L, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1, &alpha, B, 3, X, 3);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_trsm status");
    fb_sparse_destroy(L);
}

static void test_fb_sparse_trsv(void) {
    fb_sparse_mat_t *L = make_lower_tri_s();
    float alpha = 1.0f;
    float y[3] = {1.0f, 3.0f, 6.0f};
    float x[3] = {0.0f, 0.0f, 0.0f};
    fb_status_t status =
        fb_sparse_trsv(L, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, &alpha, y, x);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_trsv status");
    fb_sparse_destroy(L);
}

static void test_fb_sparse_trsm_transpose(void) {
    fb_sparse_mat_t *L = make_lower_tri_s();
    float alpha = 1.0f;
    float B[6] = {6.0f, 3.0f, 1.0f, -1.0f, -2.0f, -1.0f};
    float X[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    fb_status_t status =
        fb_sparse_trsm(L, FB_SPARSE_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 2, &alpha, B, 3, X, 3);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_trsm transpose status");
    ASSERT_EQ_FLT(X[0], 1.0f, 1e-5f, "fb_sparse_trsm transpose X(0,0)");
    ASSERT_EQ_FLT(X[1], 1.0f, 1e-5f, "fb_sparse_trsm transpose X(1,0)");
    ASSERT_EQ_FLT(X[2], 1.0f, 1e-5f, "fb_sparse_trsm transpose X(2,0)");
    ASSERT_EQ_FLT(X[3], 2.0f, 1e-5f, "fb_sparse_trsm transpose X(0,1)");
    ASSERT_EQ_FLT(X[4], 0.0f, 1e-5f, "fb_sparse_trsm transpose X(1,1)");
    ASSERT_EQ_FLT(X[5], -1.0f, 1e-5f, "fb_sparse_trsm transpose X(2,1)");
    fb_sparse_destroy(L);
}

static void test_fb_sparse_trsv_transpose(void) {
    fb_sparse_mat_t *L = make_lower_tri_s();
    float alpha = 1.0f;
    float y[3] = {6.0f, 3.0f, 1.0f};
    float x[3] = {0.0f, 0.0f, 0.0f};
    fb_status_t status =
        fb_sparse_trsv(L, FB_SPARSE_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, &alpha, y, x);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sparse_trsv transpose status");
    ASSERT_EQ_FLT(x[0], 1.0f, 1e-5f, "fb_sparse_trsv transpose x[0]");
    ASSERT_EQ_FLT(x[1], 1.0f, 1e-5f, "fb_sparse_trsv transpose x[1]");
    ASSERT_EQ_FLT(x[2], 1.0f, 1e-5f, "fb_sparse_trsv transpose x[2]");
    fb_sparse_destroy(L);
}

int main(void) {
    test_fb_sparse_add();
    test_fb_sparse_bicg();
    test_fb_sparse_bicgstab();
    test_fb_sparse_cg();
    test_fb_sparse_create_bsr();
    test_fb_sparse_create_coo();
    test_fb_sparse_create_csc();
    test_fb_sparse_create_csr();
    test_fb_sparse_fgmres();
    test_fb_sparse_gmres();
    test_fb_sparse_hermm();
    test_fb_sparse_hermv();
    test_fb_sparse_minres();
    test_fb_sparse_mm();
    test_fb_sparse_mv();
    test_fb_sparse_precond_apply();
    test_fb_sparse_precond_gs();
    test_fb_sparse_precond_ic0_create();
    test_fb_sparse_precond_ilu0_create();
    test_fb_sparse_precond_ilup_create();
    test_fb_sparse_precond_jacobi_create();
    test_fb_sparse_precond_trsv_lower();
    test_fb_sparse_prune_to_2_4();
    test_fb_sparse_qmr();
    test_fb_sparse_symm();
    test_fb_sparse_symv();
    test_fb_sparse_syr2k();
    test_fb_sparse_syrk();
    test_fb_sparse_tfqmr();
    test_fb_sparse_trsm();
    test_fb_sparse_trsm_transpose();
    test_fb_sparse_trsv();
    test_fb_sparse_trsv_transpose();

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
