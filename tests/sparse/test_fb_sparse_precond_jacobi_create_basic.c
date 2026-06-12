#include "fb_sparse.h"
#include "test_common.h"

static fb_sparse_mat_t *make_sparse_d_diag(void) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    double values[2] = {1.5, -2.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_d_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return status == FB_STATUS_SUCCESS ? mat : NULL;
}

static void assert_exported_d_diag(fb_sparse_mat_t *mat, const char *prefix) {
    int rows = 0;
    int cols = 0;
    int nnz = 0;
    int *row_ptr = NULL;
    int *col_ind = NULL;
    double *values = NULL;
    char label[64];

    ASSERT_EQ_INT((int)fb_sparse_export_csr_d(mat, &rows, &cols, &nnz, &row_ptr, &col_ind, &values),
                  (int)FB_STATUS_SUCCESS, "export status");
    ASSERT_EQ_INT(rows, 2, prefix);
    ASSERT_EQ_INT(cols, 2, prefix);
    ASSERT_EQ_INT(nnz, 2, prefix);
    snprintf(label, sizeof(label), "%s row_ptr[0]", prefix);
    ASSERT_EQ_INT(row_ptr[0], 0, label);
    snprintf(label, sizeof(label), "%s row_ptr[1]", prefix);
    ASSERT_EQ_INT(row_ptr[1], 1, label);
    snprintf(label, sizeof(label), "%s row_ptr[2]", prefix);
    ASSERT_EQ_INT(row_ptr[2], 2, label);
    snprintf(label, sizeof(label), "%s col_ind[0]", prefix);
    ASSERT_EQ_INT(col_ind[0], 0, label);
    snprintf(label, sizeof(label), "%s col_ind[1]", prefix);
    ASSERT_EQ_INT(col_ind[1], 1, label);
    snprintf(label, sizeof(label), "%s values[0]", prefix);
    ASSERT_EQ_DBL(values[0], 1.5, 1e-12, label);
    snprintf(label, sizeof(label), "%s values[1]", prefix);
    ASSERT_EQ_DBL(values[1], -2.0, 1e-12, label);
}

static void test_fb_sparse_precond_jacobi_create_copies_matrix(void) {
    TEST_CASE("fb_sparse_precond_jacobi_create copies the input matrix");

    fb_sparse_mat_t *a = make_sparse_d_diag();
    fb_sparse_mat_t *p = NULL;

    ASSERT_TRUE(a != NULL, "fb_sparse_precond_jacobi_create input created");
    if (!a) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_precond_jacobi_create(&p, a), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_precond_jacobi_create status");
    ASSERT_TRUE(p != NULL, "fb_sparse_precond_jacobi_create output created");
    ASSERT_TRUE(p != a, "fb_sparse_precond_jacobi_create returns copy");
    assert_exported_d_diag(p, "jacobi_create");
    fb_sparse_destroy(p);
    fb_sparse_destroy(a);
}

static void test_fb_sparse_precond_jacobi_create_rejects_null_input(void) {
    TEST_CASE("fb_sparse_precond_jacobi_create rejects NULL input");

    fb_sparse_mat_t *p = NULL;
    ASSERT_EQ_INT((int)fb_sparse_precond_jacobi_create(&p, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_precond_jacobi_create NULL input");
    ASSERT_TRUE(p == NULL, "fb_sparse_precond_jacobi_create preserves NULL output");
}

int main(void) {
    TEST_SUITE("fb_sparse_precond_jacobi_create_basic");
    test_fb_sparse_precond_jacobi_create_copies_matrix();
    test_fb_sparse_precond_jacobi_create_rejects_null_input();
    print_test_summary("fb_sparse_precond_jacobi_create_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
