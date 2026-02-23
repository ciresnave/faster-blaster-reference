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

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
