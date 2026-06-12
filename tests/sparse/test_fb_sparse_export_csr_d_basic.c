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

static void test_fb_sparse_export_csr_d_exports_double_storage(void) {
    TEST_CASE("fb_sparse_export_csr_d exports double CSR storage");

    fb_sparse_mat_t *mat = make_diag_d(7.0);
    int rows = 0;
    int cols = 0;
    int nnz = 0;
    int *row_ptr = NULL;
    int *col_ind = NULL;
    double *values = NULL;

    ASSERT_TRUE(mat != NULL, "fb_sparse_export_csr_d matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_export_csr_d(mat, &rows, &cols, &nnz, &row_ptr, &col_ind, &values),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_export_csr_d status");
    ASSERT_EQ_INT(rows, 3, "fb_sparse_export_csr_d rows");
    ASSERT_EQ_INT(cols, 3, "fb_sparse_export_csr_d cols");
    ASSERT_EQ_INT(nnz, 3, "fb_sparse_export_csr_d nnz");
    ASSERT_EQ_DBL(values[0], 7.0, 1.0e-12, "fb_sparse_export_csr_d value[0]");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_export_csr_d_rejects_wrong_dtype(void) {
    TEST_CASE("fb_sparse_export_csr_d rejects non-double matrices");

    fb_sparse_mat_t *mat = make_diag_s(3.0F);
    int rows = 0;
    int cols = 0;
    int nnz = 0;
    int *row_ptr = NULL;
    int *col_ind = NULL;
    double *values = NULL;

    ASSERT_TRUE(mat != NULL, "fb_sparse_export_csr_d wrong-dtype matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_export_csr_d(mat, &rows, &cols, &nnz, &row_ptr, &col_ind, &values),
                  (int)FB_STATUS_INVALID_ARG, "fb_sparse_export_csr_d wrong dtype");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_export_csr_d_basic");
    test_fb_sparse_export_csr_d_exports_double_storage();
    test_fb_sparse_export_csr_d_rejects_wrong_dtype();
    print_test_summary("fb_sparse_export_csr_d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
