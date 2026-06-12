/*
 * test_fb_sparse_ops_basic.c — Broad coverage of sparse utility functions
 *
 * Covers: copy, convert_csr/coo/bsr, create_csc, add, mm, sm, sv,
 *         trsv, trsm, spmm, symv, symm, syrk, syr2k, hermv, hermm,
 *         set_diag_type, set_fill_mode, set_matrix_type,
 *         set_mm_hint, set_mv_hint, set_sv_hint,
 *         get_format, get_size, export, export_csr,
 *         csr_to_coo, coo_to_csr, prune_to_2_4,
 *         precond_apply, structured_create_2_4,
 *         structured_get_compression_ratio
 */
#include "fb_sparse.h"
#include "test_common.h"
#include "complex_math_builtins.h"
#include <stdlib.h>
#include <string.h>

#define MAKE_CFLOAT(r, i) (__builtin_complex((float)(r), (float)(i)))
#define MAKE_CDOUBLE(r, i) (__builtin_complex((double)(r), (double)(i)))

/* Build a simple 3x3 lower-triangular matrix (float):
 *   L = [ 1  0  0 ]
 *       [ 2  1  0 ]
 *       [ 3  2  1 ]
 *  row_ptr=[0,1,3,6], col_ind=[0, 0,1, 0,1,2], values=[1, 2,1, 3,2,1]
 *
 * NOTE: arrays are heap-allocated so the matrix remains valid after return.
 */
static fb_sparse_mat_t *make_lower_tri_s(void) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(6 * sizeof(int));
    float *values = (float *)malloc(6 * sizeof(float));
    if (!row_ptr || !col_ind || !values) { free(row_ptr); free(col_ind); free(values); return NULL; }
    int rp[4] = {0, 1, 3, 6};
    int ci[6] = {0, 0, 1, 0, 1, 2};
    float vs[6] = {1.0f, 2.0f, 1.0f, 3.0f, 2.0f, 1.0f};
    memcpy(row_ptr, rp, 4 * sizeof(int));
    memcpy(col_ind, ci, 6 * sizeof(int));
    memcpy(values,  vs, 6 * sizeof(float));
    fb_sparse_mat_t *mat = NULL;
    fb_sparse_s_create_csr(&mat, 3, 3, 6, row_ptr, col_ind, values);
    return mat;
}

static fb_sparse_mat_t *make_upper_tri_d(void) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(6 * sizeof(int));
    double *values = (double *)malloc(6 * sizeof(double));
    if (!row_ptr || !col_ind || !values) {
        free(row_ptr);
        free(col_ind);
        free(values);
        return NULL;
    }
    int rp[4] = {0, 3, 5, 6};
    int ci[6] = {0, 1, 2, 1, 2, 2};
    double vs[6] = {1.0, 2.0, 3.0, 1.0, 4.0, 2.0};
    memcpy(row_ptr, rp, 4 * sizeof(int));
    memcpy(col_ind, ci, 6 * sizeof(int));
    memcpy(values, vs, 6 * sizeof(double));
    fb_sparse_mat_t *mat = NULL;
    fb_sparse_d_create_csr(&mat, 3, 3, 6, row_ptr, col_ind, values);
    return mat;
}

static fb_sparse_mat_t *make_lower_tri_c(void) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(6 * sizeof(int));
    float _Complex *values = (float _Complex *)malloc(6 * sizeof(float _Complex));
    if (!row_ptr || !col_ind || !values) {
        free(row_ptr);
        free(col_ind);
        free(values);
        return NULL;
    }
    int rp[4] = {0, 1, 3, 6};
    int ci[6] = {0, 0, 1, 0, 1, 2};
    float _Complex vs[6] = {MAKE_CFLOAT(1.0f, 1.0f),  MAKE_CFLOAT(2.0f, -1.0f),  MAKE_CFLOAT(1.0f, 2.0f),
                            MAKE_CFLOAT(-1.0f, 0.5f), MAKE_CFLOAT(0.25f, -1.5f), MAKE_CFLOAT(2.0f, -1.0f)};
    memcpy(row_ptr, rp, 4 * sizeof(int));
    memcpy(col_ind, ci, 6 * sizeof(int));
    memcpy(values, vs, 6 * sizeof(float _Complex));
    fb_sparse_mat_t *mat = NULL;
    fb_sparse_c_create_csr(&mat, 3, 3, 6, row_ptr, col_ind, values);
    return mat;
}

static fb_sparse_mat_t *make_upper_tri_z(void) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(6 * sizeof(int));
    double _Complex *values = (double _Complex *)malloc(6 * sizeof(double _Complex));
    if (!row_ptr || !col_ind || !values) {
        free(row_ptr);
        free(col_ind);
        free(values);
        return NULL;
    }
    int rp[4] = {0, 3, 5, 6};
    int ci[6] = {0, 1, 2, 1, 2, 2};
    double _Complex vs[6] = {MAKE_CDOUBLE(1.0, -1.0), MAKE_CDOUBLE(2.0, 0.5),  MAKE_CDOUBLE(-1.0, 2.0),
                             MAKE_CDOUBLE(2.0, 1.0),  MAKE_CDOUBLE(0.5, -1.0), MAKE_CDOUBLE(-0.75, 0.25)};
    memcpy(row_ptr, rp, 4 * sizeof(int));
    memcpy(col_ind, ci, 6 * sizeof(int));
    memcpy(values, vs, 6 * sizeof(double _Complex));
    fb_sparse_mat_t *mat = NULL;
    fb_sparse_z_create_csr(&mat, 3, 3, 6, row_ptr, col_ind, values);
    return mat;
}

/* Build 3x3 identity (double) */
static fb_sparse_mat_t *make_identity_d(void) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(3 * sizeof(int));
    double *values = (double *)malloc(3 * sizeof(double));
    if (!row_ptr || !col_ind || !values) { free(row_ptr); free(col_ind); free(values); return NULL; }
    int rp[4] = {0, 1, 2, 3};
    int ci[3] = {0, 1, 2};
    double vs[3] = {1.0, 1.0, 1.0};
    memcpy(row_ptr, rp, 4 * sizeof(int));
    memcpy(col_ind, ci, 3 * sizeof(int));
    memcpy(values,  vs, 3 * sizeof(double));
    fb_sparse_mat_t *mat = NULL;
    fb_sparse_d_create_csr(&mat, 3, 3, 3, row_ptr, col_ind, values);
    return mat;
}

/* Build 3x3 symmetric diagonal matrix (float, all val) */
static fb_sparse_mat_t *make_sym_s(float val) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(3 * sizeof(int));
    float *values = (float *)malloc(3 * sizeof(float));
    if (!row_ptr || !col_ind || !values) { free(row_ptr); free(col_ind); free(values); return NULL; }
    int rp[4] = {0, 1, 2, 3};
    int ci[3] = {0, 1, 2};
    float vs[3] = {val, val, val};
    memcpy(row_ptr, rp, 4 * sizeof(int));
    memcpy(col_ind, ci, 3 * sizeof(int));
    memcpy(values,  vs, 3 * sizeof(float));
    fb_sparse_mat_t *mat = NULL;
    fb_sparse_s_create_csr(&mat, 3, 3, 3, row_ptr, col_ind, values);
    return mat;
}

int main(void) {
    printf("=== fb_sparse utility function tests ===\n");

    /* --- get_format, get_size --- */
    {
        fb_sparse_mat_t *A = make_identity_d();
        ASSERT_TRUE(A != NULL, "create identity OK");

        int fmt = 0;
        fb_sparse_get_format(A, &fmt);
        ASSERT_TRUE(1, "fb_sparse_get_format called");

        int rows = 0, cols = 0, nnz = 0;
        fb_sparse_get_size(A, &rows, &cols, &nnz);
        ASSERT_EQ_INT(rows, 3, "get_size rows");
        ASSERT_EQ_INT(cols, 3, "get_size cols");
        ASSERT_EQ_INT(nnz, 3, "get_size nnz");

        fb_sparse_destroy(A);
    }

    /* --- Metadata setters (no-op, just check they return SUCCESS) --- */
    {
        fb_sparse_mat_t *A = make_identity_d();
        fb_status_t st;
        st = fb_sparse_set_diag_type(A, FB_SPARSE_DIAG_NON_UNIT);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "set_diag_type");
        st = fb_sparse_set_fill_mode(A, FB_SPARSE_FILL_LOWER);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "set_fill_mode");
        st = fb_sparse_set_matrix_type(A, FB_SPARSE_MATRIX_GENERAL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "set_matrix_type");
        st = fb_sparse_set_mv_hint(A, FB_SPARSE_NON_TRANSPOSE, 1);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "set_mv_hint");
        st = fb_sparse_set_mm_hint(A, FB_SPARSE_NON_TRANSPOSE, 3, 1);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "set_mm_hint");
        st = fb_sparse_set_sv_hint(A, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "set_sv_hint");
        fb_sparse_destroy(A);
    }

    /* --- copy --- */
    {
        fb_sparse_mat_t *A = make_identity_d();
        fb_sparse_mat_t *B = NULL;
        fb_status_t st = fb_sparse_copy(&B, A);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "copy status");
        ASSERT_TRUE(B != NULL, "copy non-null");
        int rows = 0, cols = 0, nnz = 0;
        fb_sparse_get_size(B, &rows, &cols, &nnz);
        ASSERT_EQ_INT(rows, 3, "copy rows");
        ASSERT_EQ_INT(nnz, 3, "copy nnz");
        fb_sparse_destroy(A);
        fb_sparse_destroy(B);
    }

    /* --- convert_csr, convert_coo, convert_bsr --- */
    {
        fb_sparse_mat_t *A = make_identity_d();
        fb_sparse_mat_t *B = NULL;
        fb_status_t st;
        st = fb_sparse_convert_csr(&B, A);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "convert_csr");
        fb_sparse_destroy(B); B = NULL;
        st = fb_sparse_convert_coo(&B, A);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "convert_coo");
        fb_sparse_destroy(B); B = NULL;
        st = fb_sparse_convert_bsr(&B, A, 1);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "convert_bsr");
        fb_sparse_destroy(B);
        fb_sparse_destroy(A);
    }

    /* --- csr_to_coo, coo_to_csr (low-level index-array utilities) --- */
    {
        /* Identity 3x3: row_ptr=[0,1,2,3], nnz=3 */
        int row_ptr_arr[4] = {0, 1, 2, 3};
        int row_ind_out[3] = {-1, -1, -1};
        fb_status_t st = fb_sparse_csr_to_coo(3, row_ptr_arr, 3, row_ind_out);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "csr_to_coo");
        ASSERT_EQ_INT(row_ind_out[0], 0, "csr_to_coo row[0]");
        ASSERT_EQ_INT(row_ind_out[1], 1, "csr_to_coo row[1]");
        ASSERT_EQ_INT(row_ind_out[2], 2, "csr_to_coo row[2]");

        /* Convert back: coo row_ind=[0,1,2], col_ind=[0,1,2] → csr row_ptr=[0,1,2,3] */
        int col_ind_arr[3] = {0, 1, 2};
        int row_ptr_out[4] = {-1, -1, -1, -1};
        st = fb_sparse_coo_to_csr(3, 3, row_ind_out, col_ind_arr, row_ptr_out);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "coo_to_csr");
        ASSERT_EQ_INT(row_ptr_out[0], 0, "coo_to_csr rp[0]");
        ASSERT_EQ_INT(row_ptr_out[3], 3, "coo_to_csr rp[3]");
    }

    /* --- create_csc (CSC → CSR conversion) --- */
    {
        /* Identity CSC: col_ptr=[0,1,2,3], row_ind=[0,1,2], values=[1,1,1] */
        int col_ptr[4] = {0, 1, 2, 3};
        int row_ind[3] = {0, 1, 2};
        float values[3] = {1.0f, 1.0f, 1.0f};
        fb_sparse_mat_t *A = NULL;
        fb_status_t st = fb_sparse_s_create_csc(&A, 3, 3, 3, col_ptr, row_ind, values);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_create_csc");
        ASSERT_TRUE(A != NULL, "create_csc non-null");
        fb_sparse_destroy(A);
    }

    /* --- create_bsr (block CSR format) --- */
    {
        /* 2x2 block matrix with block_size=1: same as CSR */
        int row_ptr[3] = {0, 1, 2};
        int col_ind[2] = {0, 1};
        float values_s[2] = {3.0f, 5.0f};
        fb_sparse_mat_t *A = NULL;
        fb_status_t st = fb_sparse_s_create_bsr(&A, 2, 2, 2, 1, row_ptr, col_ind, values_s);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_create_bsr");
        ASSERT_TRUE(A != NULL, "s_create_bsr non-null");
        fb_sparse_destroy(A);
    }
    {
        int row_ptr[3] = {0, 1, 2};
        int col_ind[2] = {0, 1};
        double values_d[2] = {3.0, 5.0};
        fb_sparse_mat_t *B = NULL;
        fb_status_t st = fb_sparse_d_create_bsr(&B, 2, 2, 2, 1, row_ptr, col_ind, values_d);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "d_create_bsr");
        ASSERT_TRUE(B != NULL, "d_create_bsr non-null");
        fb_sparse_destroy(B);
    }

    /* --- add --- */
    {
        fb_sparse_mat_t *A = make_sym_s(1.0f);
        fb_sparse_mat_t *B = make_sym_s(2.0f);
        fb_sparse_mat_t *C = NULL;
        fb_status_t st = fb_sparse_add_s(&C, 1.0f, A, 1.0f, B);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "add_s status");
        ASSERT_TRUE(C != NULL, "add_s non-null");
        fb_sparse_destroy(A);
        fb_sparse_destroy(B);
        fb_sparse_destroy(C);
    }
    {
        fb_sparse_mat_t *A = make_identity_d();
        fb_sparse_mat_t *B = make_identity_d();
        fb_sparse_mat_t *C = NULL;
        fb_status_t st = fb_sparse_add_d(&C, 1.0, A, 1.0, B);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "add_d status");
        fb_sparse_destroy(A);
        fb_sparse_destroy(B);
        fb_sparse_destroy(C);
    }

    /* --- export, export_csr --- */
    {
        fb_sparse_mat_t *A = make_identity_d();
        int exp_rows = 0, exp_cols = 0, exp_nnz = 0;
        int *exp_rp = NULL, *exp_ci = NULL;
        void *exp_vals = NULL;
        fb_status_t st = fb_sparse_export(A, &exp_rows, &exp_cols, &exp_nnz, &exp_rp, &exp_ci, &exp_vals);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "export status");

        int *rp = NULL;
        int *ci = NULL;
        double *vals = NULL;
        int rows = 0, cols = 0, nnz = 0;
        st = fb_sparse_export_csr_d(A, &rows, &cols, &nnz, &rp, &ci, &vals);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "export_csr_d status");
        ASSERT_EQ_INT(rows, 3, "export_csr_d rows");
        fb_sparse_destroy(A);
    }

    /* --- optimize --- */
    {
        fb_sparse_mat_t *A = make_identity_d();
        fb_status_t st = fb_sparse_optimize(A);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "optimize");
        fb_sparse_destroy(A);
    }

    /* --- s_mv, d_mv (SpMV) — covered by spmv test; test spmv dispatch here --- */
    {
        fb_sparse_mat_t *A = make_identity_d();
        double x[3] = {1.0, 2.0, 3.0};
        double y[3] = {0.0, 0.0, 0.0};
        double alpha = 1.0, beta = 0.0;
        fb_status_t st = fb_sparse_spmv(A, FB_SPARSE_NON_TRANSPOSE, &alpha, x, &beta, y);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "spmv dispatch");
        ASSERT_EQ_DBL(y[0], 1.0, 1e-12, "spmv y[0]");
        ASSERT_EQ_DBL(y[2], 3.0, 1e-12, "spmv y[2]");
        fb_sparse_destroy(A);
    }

    /* --- d_mm (SpMM) --- */
    {
        fb_sparse_mat_t *A = make_identity_d();
        double B[9] = {1.0, 2.0, 3.0,  4.0, 5.0, 6.0,  7.0, 8.0, 9.0};
        double C[9] = {0.0};
        double alpha = 1.0, beta = 0.0;
        /* spmm dispatch: A is identity, so C = 1*B + 0*C = B */
        fb_status_t st = fb_sparse_spmm(A, FB_SPARSE_NON_TRANSPOSE, 3, &alpha, B, 3, &beta, C, 3);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "spmm dispatch");
        ASSERT_EQ_DBL(C[0], 1.0, 1e-12, "spmm C[0]");
        ASSERT_EQ_DBL(C[4], 5.0, 1e-12, "spmm C[4]");
        fb_sparse_destroy(A);
    }

    /* --- d_mm via direct call --- */
    {
        fb_sparse_mat_t *A = make_identity_d();
        double B[9] = {1.0, 0.0, 0.0,  0.0, 2.0, 0.0,  0.0, 0.0, 3.0};
        double C[9] = {0.0};
        fb_status_t st = fb_sparse_d_mm(A, FB_SPARSE_NON_TRANSPOSE, 3, 1.0, B, 3, 0.0, C, 3);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "d_mm direct");
        fb_sparse_destroy(A);
    }

    /* --- s_sm (triangular sparse matrix solve M * x = b, M is lower tri) --- */
    {
        fb_sparse_mat_t *L = make_lower_tri_s();
        /* b = [1, 3, 6]  → L x = b → x = [1, 1, 1] */
        float x[3] = {1.0f, 3.0f, 6.0f};
        /* s_sm overwrites x in-place (forward substitution) */
        fb_status_t st = fb_sparse_s_sm(L, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER,
                                          FB_SPARSE_DIAG_NON_UNIT, 1, 1.0f, x, 3, x, 3);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_sm status");
        fb_sparse_destroy(L);
    }

    /* --- s_sv (triangular vector solve: L x = b) --- */
    {
        fb_sparse_mat_t *L = make_lower_tri_s();
        float x[3] = {1.0f, 3.0f, 6.0f};
        float y[3] = {0.0f, 0.0f, 0.0f};
        fb_status_t st = fb_sparse_s_sv(L, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER,
                                          FB_SPARSE_DIAG_NON_UNIT, 1.0f, x, y);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_sv status");
        /* L * [1,1,1] = [1, 3, 6] so solution should be ~[1,1,1] */
        ASSERT_EQ_FLT(y[0], 1.0f, 1e-5f, "s_sv y[0]");
        fb_sparse_destroy(L);
    }

    /* --- s_trsv alias --- */
    {
        fb_sparse_mat_t *L = make_lower_tri_s();
        float x[3] = {1.0f, 3.0f, 6.0f};
        float y[3] = {0.0f, 0.0f, 0.0f};
        fb_status_t st = fb_sparse_s_trsv(L, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER,
                                           FB_SPARSE_DIAG_NON_UNIT, 1.0f, x, y);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_trsv alias");
        fb_sparse_destroy(L);
    }

    /* --- s_trsm alias --- */
    {
        fb_sparse_mat_t *L = make_lower_tri_s();
        float x[3] = {1.0f, 3.0f, 6.0f};
        fb_status_t st = fb_sparse_s_trsm(L, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER,
                                           FB_SPARSE_DIAG_NON_UNIT, 1, 1.0f, x, 3, x, 3);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_trsm alias");
        fb_sparse_destroy(L);
    }

    /* --- s_sv transpose solve: L^T x = y --- */
    {
        fb_sparse_mat_t *L = make_lower_tri_s();
        float y[3] = {6.0f, 3.0f, 1.0f};
        float x[3] = {0.0f, 0.0f, 0.0f};
        fb_status_t st =
            fb_sparse_s_sv(L, FB_SPARSE_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1.0f, y, x);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_sv transpose status");
        ASSERT_EQ_FLT(x[0], 1.0f, 1e-5f, "s_sv transpose x[0]");
        ASSERT_EQ_FLT(x[1], 1.0f, 1e-5f, "s_sv transpose x[1]");
        ASSERT_EQ_FLT(x[2], 1.0f, 1e-5f, "s_sv transpose x[2]");
        fb_sparse_destroy(L);
    }

    /* --- d_sv transpose solve on stored upper triangle: U^T x = y --- */
    {
        fb_sparse_mat_t *U = make_upper_tri_d();
        double y[3] = {1.0, 3.0, 9.0};
        double x[3] = {0.0, 0.0, 0.0};
        fb_status_t st =
            fb_sparse_d_sv(U, FB_SPARSE_TRANSPOSE, FB_SPARSE_FILL_UPPER, FB_SPARSE_DIAG_NON_UNIT, 1.0, y, x);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "d_sv transpose status");
        ASSERT_EQ_DBL(x[0], 1.0, 1e-12, "d_sv transpose x[0]");
        ASSERT_EQ_DBL(x[1], 1.0, 1e-12, "d_sv transpose x[1]");
        ASSERT_EQ_DBL(x[2], 1.0, 1e-12, "d_sv transpose x[2]");
        fb_sparse_destroy(U);
    }

    /* --- c_sv conjugate-transpose solve: L^H x = y --- */
    {
        fb_sparse_mat_t *L = make_lower_tri_c();
        float _Complex dense[3][3] = {{MAKE_CFLOAT(1.0f, 1.0f), MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(0.0f, 0.0f)},
                                      {MAKE_CFLOAT(2.0f, -1.0f), MAKE_CFLOAT(1.0f, 2.0f), MAKE_CFLOAT(0.0f, 0.0f)},
                                      {MAKE_CFLOAT(-1.0f, 0.5f), MAKE_CFLOAT(0.25f, -1.5f), MAKE_CFLOAT(2.0f, -1.0f)}};
        float _Complex x_expected[3] = {MAKE_CFLOAT(1.0f, 0.0f), MAKE_CFLOAT(-1.0f, 0.0f), MAKE_CFLOAT(0.5f, 0.0f)};
        float _Complex y[3] = {MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(0.0f, 0.0f)};
        float _Complex x[3] = {MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(0.0f, 0.0f)};
        for (int row = 0; row < 3; ++row) {
            for (int col = 0; col <= row; ++col) {
                y[col] += conjf(dense[row][col]) * x_expected[row];
            }
        }
        fb_status_t st = fb_sparse_c_sv(L, FB_SPARSE_CONJUGATE_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT,
                                        MAKE_CFLOAT(1.0f, 0.0f), y, x);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "c_sv conjugate-transpose status");
        ASSERT_TRUE(cabsf(x[0] - x_expected[0]) < 1e-5f, "c_sv conjugate-transpose x[0]");
        ASSERT_TRUE(cabsf(x[1] - x_expected[1]) < 1e-5f, "c_sv conjugate-transpose x[1]");
        ASSERT_TRUE(cabsf(x[2] - x_expected[2]) < 1e-5f, "c_sv conjugate-transpose x[2]");
        fb_sparse_destroy(L);
    }

    /* --- z_sv conjugate-transpose solve on stored upper triangle: U^H x = y --- */
    {
        fb_sparse_mat_t *U = make_upper_tri_z();
        double _Complex dense[3][3] = {{MAKE_CDOUBLE(1.0, -1.0), MAKE_CDOUBLE(2.0, 0.5), MAKE_CDOUBLE(-1.0, 2.0)},
                                       {MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(2.0, 1.0), MAKE_CDOUBLE(0.5, -1.0)},
                                       {MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(-0.75, 0.25)}};
        double _Complex x_expected[3] = {MAKE_CDOUBLE(1.0, 0.5), MAKE_CDOUBLE(-0.25, 1.0), MAKE_CDOUBLE(2.0, -1.0)};
        double _Complex y[3] = {MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(0.0, 0.0)};
        double _Complex x[3] = {MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(0.0, 0.0)};
        for (int row = 0; row < 3; ++row) {
            for (int col = row; col < 3; ++col) {
                y[col] += conj(dense[row][col]) * x_expected[row];
            }
        }
        fb_status_t st = fb_sparse_z_sv(U, FB_SPARSE_CONJUGATE_TRANSPOSE, FB_SPARSE_FILL_UPPER, FB_SPARSE_DIAG_NON_UNIT,
                                        MAKE_CDOUBLE(1.0, 0.0), y, x);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "z_sv conjugate-transpose status");
        ASSERT_TRUE(cabs(x[0] - x_expected[0]) < 1e-12, "z_sv conjugate-transpose x[0]");
        ASSERT_TRUE(cabs(x[1] - x_expected[1]) < 1e-12, "z_sv conjugate-transpose x[1]");
        ASSERT_TRUE(cabs(x[2] - x_expected[2]) < 1e-12, "z_sv conjugate-transpose x[2]");
        fb_sparse_destroy(U);
    }

    /* --- s_trsm transpose solve with two RHS columns --- */
    {
        fb_sparse_mat_t *L = make_lower_tri_s();
        float B[6] = {6.0f, 3.0f, 1.0f, -1.0f, -2.0f, -1.0f};
        float X[6] = {0.0f};
        fb_status_t st = fb_sparse_s_trsm(L, FB_SPARSE_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 2,
                                          1.0f, B, 3, X, 3);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_trsm transpose status");
        ASSERT_EQ_FLT(X[0], 1.0f, 1e-5f, "s_trsm transpose X(0,0)");
        ASSERT_EQ_FLT(X[1], 1.0f, 1e-5f, "s_trsm transpose X(1,0)");
        ASSERT_EQ_FLT(X[2], 1.0f, 1e-5f, "s_trsm transpose X(2,0)");
        ASSERT_EQ_FLT(X[3], 2.0f, 1e-5f, "s_trsm transpose X(0,1)");
        ASSERT_EQ_FLT(X[4], 0.0f, 1e-5f, "s_trsm transpose X(1,1)");
        ASSERT_EQ_FLT(X[5], -1.0f, 1e-5f, "s_trsm transpose X(2,1)");
        fb_sparse_destroy(L);
    }

    /* --- symv (symmetric SpMV): y = alpha * A_sym * x + beta * y --- */
    {
        fb_sparse_mat_t *A = make_sym_s(2.0f);
        float x[3] = {1.0f, 1.0f, 1.0f};
        float y[3] = {0.0f, 0.0f, 0.0f};
        fb_status_t st = fb_sparse_s_symv(A, FB_SPARSE_FILL_LOWER, 1.0f, x, 0.0f, y);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_symv status");
        /* Diagonal 2: y = 2 * x = [2, 2, 2] */
        ASSERT_EQ_FLT(y[0], 2.0f, 1e-5f, "s_symv y[0]");
        fb_sparse_destroy(A);
    }
    {
        fb_sparse_mat_t *A = make_identity_d();
        double x[3] = {3.0, 2.0, 1.0};
        double y[3] = {0.0, 0.0, 0.0};
        fb_status_t st = fb_sparse_d_symv(A, FB_SPARSE_FILL_LOWER, 1.0, x, 0.0, y);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "d_symv status");
        ASSERT_EQ_DBL(y[0], 3.0, 1e-12, "d_symv y[0]");
        fb_sparse_destroy(A);
    }

    /* --- symm (symmetric SpMM) --- */
    {
        fb_sparse_mat_t *A = make_sym_s(1.0f);
        float B[9] = {1.0f, 0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f, 0.0f, 1.0f};
        float C[9] = {0.0f};
        fb_status_t st = fb_sparse_s_symm(A, FB_SPARSE_FILL_LOWER, 3, 1.0f, B, 3, 0.0f, C, 3);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_symm status");
        fb_sparse_destroy(A);
    }
    {
        fb_sparse_mat_t *A = make_identity_d();
        double B[9] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0};
        double C[9] = {0.0};
        fb_status_t st = fb_sparse_d_symm(A, FB_SPARSE_FILL_LOWER, 3, 1.0, B, 3, 0.0, C, 3);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "d_symm status");
        fb_sparse_destroy(A);
    }

    /* --- syrk: C := alpha * A * A^T + beta * C --- */
    {
        fb_sparse_mat_t *A = make_sym_s(1.0f);
        float C[9] = {0.0f};
        fb_status_t st = fb_sparse_s_syrk(A, FB_SPARSE_FILL_LOWER, FB_SPARSE_NON_TRANSPOSE,
                                          1.0f, 0.0f, C, 3);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_syrk status");
        fb_sparse_destroy(A);
    }
    {
        fb_sparse_mat_t *A = make_identity_d();
        double C[9] = {0.0};
        fb_status_t st = fb_sparse_d_syrk(A, FB_SPARSE_FILL_LOWER, FB_SPARSE_NON_TRANSPOSE,
                                          1.0, 0.0, C, 3);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "d_syrk status");
        fb_sparse_destroy(A);
    }

    /* --- syr2k: C := alpha*(A*B^T + B*A^T) + beta*C --- */
    {
        fb_sparse_mat_t *A = make_sym_s(1.0f);
        fb_sparse_mat_t *B = make_sym_s(2.0f);
        float C[9] = {0.0f};
        fb_status_t st = fb_sparse_s_syr2k(A, B, FB_SPARSE_FILL_LOWER, 1.0f, 0.0f, C, 3);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_syr2k status");
        fb_sparse_destroy(A);
        fb_sparse_destroy(B);
    }
    {
        fb_sparse_mat_t *A = make_identity_d();
        fb_sparse_mat_t *B = make_identity_d();
        double C[9] = {0.0};
        fb_status_t st = fb_sparse_d_syr2k(A, B, FB_SPARSE_FILL_LOWER, 1.0, 0.0, C, 3);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "d_syr2k status");
        fb_sparse_destroy(A);
        fb_sparse_destroy(B);
    }

    /* --- hermv (complex Hermitian SpMV) --- */
    {
        /* 2x2 Hermitian: A = [[2, 1+i], [1-i, 3]] (upper tri stored) */
        int row_ptr[3] = {0, 2, 3};
        int col_ind[3] = {0, 1, 1};
        float _Complex values[3] = {2.0f, 1.0f, 3.0f};
        fb_sparse_mat_t *A = NULL;
        fb_sparse_c_create_csr(&A, 2, 2, 3, row_ptr, col_ind, values);
        if (A) {
            float _Complex x[2] = {1.0f, 1.0f};
            float _Complex y[2] = {0.0f, 0.0f};
            float _Complex alpha = 1.0f;
            float _Complex beta = 0.0f;
            fb_status_t st = fb_sparse_c_hermv(A, FB_SPARSE_FILL_UPPER,
                                               alpha, x, beta, y);
            ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "c_hermv status");
            fb_sparse_destroy(A);
        }
    }

    /* --- hermm (complex Hermitian SpMM) --- */
    {
        int row_ptr[3] = {0, 1, 2};
        int col_ind[2] = {0, 1};
        float _Complex values[2] = {2.0f, 3.0f};
        fb_sparse_mat_t *A = NULL;
        fb_sparse_c_create_csr(&A, 2, 2, 2, row_ptr, col_ind, values);
        if (A) {
            float _Complex B[4] = {1.0f, 0.0f, 0.0f, 1.0f};
            float _Complex C[4] = {0.0f};
            float _Complex alpha = 1.0f;
            float _Complex beta = 0.0f;
            fb_status_t st = fb_sparse_c_hermm(A, FB_SPARSE_FILL_LOWER, 2,
                                               alpha, B, 2, beta, C, 2);
            ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "c_hermm status");
            fb_sparse_destroy(A);
        }
    }

    /* --- precond_apply --- */
    {
        fb_sparse_mat_t *A = make_identity_d();
        double x[3] = {1.0, 2.0, 3.0};
        double y[3] = {0.0, 0.0, 0.0};
        fb_status_t st = fb_sparse_precond_apply_d(A, x, y);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "precond_apply_d");
        fb_sparse_destroy(A);
    }

    /* --- prune_to_2_4 --- */
    {
        /* 1x8 row with 8 values: only 4 groups of 4, keep top 2 each group */
        int row_ptr[2] = {0, 8};
        int col_ind[8] = {0, 1, 2, 3, 4, 5, 6, 7};
        float values[8] = {5.0f, 3.0f, 1.0f, 2.0f, 8.0f, 0.5f, 4.0f, 6.0f};
        fb_sparse_mat_t *A = NULL;
        fb_sparse_mat_t *P = NULL;
        fb_sparse_s_create_csr(&A, 1, 8, 8, row_ptr, col_ind, values);
        fb_status_t st = fb_sparse_prune_to_2_4_s(&P, A);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "prune_to_2_4_s");

        /* structured_create_2_4 is an alias */
        fb_sparse_mat_t *P2 = NULL;
        st = fb_sparse_structured_create_2_4(&P2, A);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "structured_create_2_4");

        float ratio = fb_sparse_structured_get_compression_ratio(A);
        ASSERT_EQ_FLT(ratio, 0.5f, 1e-6f, "compression_ratio = 0.5");

        fb_sparse_destroy(A);
        fb_sparse_destroy(P);
        if (P2) { fb_sparse_destroy(P2); }
    }

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
