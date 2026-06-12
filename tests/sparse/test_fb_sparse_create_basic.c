/*
 * test_fb_sparse_create_basic.c — create, export, destroy roundtrip
 */
#include "fb_sparse.h"
#include "test_common.h"


int main(void) {
    printf("=== fb_sparse create tests ===\n");

    /* 2x2 identity: row_ptr=[0,1,2], col_ind=[0,1], values=[1,1] */
    int row_ptr[3] = {0, 1, 2};
    int col_ind[2] = {0, 1};
    double values[2] = {1.0, 1.0};

    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_d_create_csr(&mat, 2, 2, 2, row_ptr, col_ind, values);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "create_csr_d status");
    ASSERT_TRUE(mat != NULL, "mat non-NULL");

    /* optimize (no-op, but should succeed) */
    st = fb_sparse_optimize(mat);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "optimize status");

    /* export and verify */
    int er, ec, ennz;
    int *erp = NULL;
    int *eci = NULL;
    double *ev = NULL;
    st = fb_sparse_export_csr_d(mat, &er, &ec, &ennz, &erp, &eci, &ev);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "export_csr_d status");
    ASSERT_EQ_INT(er, 2, "exported rows=2");
    ASSERT_EQ_INT(ec, 2, "exported cols=2");
    ASSERT_EQ_INT(ennz, 2, "exported nnz=2");
    ASSERT_EQ_DBL(ev[0], 1.0, 1e-14, "val[0]=1");
    ASSERT_EQ_DBL(ev[1], 1.0, 1e-14, "val[1]=1");

    fb_sparse_destroy(mat);

    /* COO creation */
    int row_ind2[3] = {0, 1, 1};
    int col_ind2[3] = {0, 0, 1};
    float vals2[3] = {3.0f, 1.0f, 2.0f};
    fb_sparse_mat_t *mat2 = NULL;
    st = fb_sparse_s_create_coo(&mat2, 2, 2, 3, row_ind2, col_ind2, vals2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "create_coo_s status");
    fb_sparse_destroy(mat2);

    /* CSC creation should convert into owned CSR storage cleanly. */
    {
        int col_ptr[4] = {0, 1, 2, 3};
        int row_ind[3] = {0, 1, 1};
        double csc_values[3] = {7.0, 9.0, 5.0};
        fb_sparse_mat_t *mat3 = NULL;
        int rows = 0;
        int cols = 0;
        int nnz = 0;
        int *out_row_ptr = NULL;
        int *out_col_ind = NULL;
        double *out_values = NULL;

        st = fb_sparse_d_create_csc(&mat3, 3, 3, 3, col_ptr, row_ind, csc_values);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "create_csc_d status");
        ASSERT_TRUE(mat3 != NULL, "create_csc_d matrix created");
        st = fb_sparse_export_csr_d(mat3, &rows, &cols, &nnz, &out_row_ptr, &out_col_ind, &out_values);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "export_csc_as_csr_d status");
        ASSERT_EQ_INT(out_row_ptr[0], 0, "create_csc_d row_ptr[0]");
        ASSERT_EQ_INT(out_row_ptr[1], 1, "create_csc_d row_ptr[1]");
        ASSERT_EQ_INT(out_row_ptr[2], 3, "create_csc_d row_ptr[2]");
        ASSERT_EQ_INT(out_row_ptr[3], 3, "create_csc_d row_ptr[3]");
        ASSERT_EQ_INT(out_col_ind[0], 0, "create_csc_d col_ind[0]");
        ASSERT_EQ_INT(out_col_ind[1], 1, "create_csc_d col_ind[1]");
        ASSERT_EQ_INT(out_col_ind[2], 2, "create_csc_d col_ind[2]");
        ASSERT_EQ_DBL(out_values[0], 7.0, 1e-14, "create_csc_d values[0]");
        ASSERT_EQ_DBL(out_values[1], 9.0, 1e-14, "create_csc_d values[1]");
        ASSERT_EQ_DBL(out_values[2], 5.0, 1e-14, "create_csc_d values[2]");
        fb_sparse_destroy(mat3);
    }

    {
        int brow_ptr[2] = {0, 1};
        int bcol_ind[1] = {0};
        double bvals[4] = {1.0, 0.0, 0.0, 1.0};
        fb_sparse_mat_t *mat4 = NULL;

        st = fb_sparse_d_create_bsr(&mat4, 2, 2, 1, 2, brow_ptr, bcol_ind, bvals);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "create_bsr_d status");
        ASSERT_TRUE(mat4 != NULL, "create_bsr_d matrix created");
        fb_sparse_destroy(mat4);
    }

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
