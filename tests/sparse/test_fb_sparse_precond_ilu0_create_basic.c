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

static void test_fb_sparse_precond_ilu0_create_copies_matrix(void) {
    TEST_CASE("fb_sparse_precond_ilu0_create copies the input matrix");

    fb_sparse_mat_t *a = make_sparse_d_diag();
    fb_sparse_mat_t *p = NULL;
    int rows = 0;
    int cols = 0;
    int nnz = 0;
    int *row_ptr = NULL;
    int *col_ind = NULL;
    double *values = NULL;

    ASSERT_TRUE(a != NULL, "fb_sparse_precond_ilu0_create input created");
    if (!a) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_precond_ilu0_create(&p, a), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_precond_ilu0_create status");
    ASSERT_TRUE(p != NULL, "fb_sparse_precond_ilu0_create output created");
    ASSERT_TRUE(p != a, "fb_sparse_precond_ilu0_create returns copy");
    ASSERT_EQ_INT((int)fb_sparse_export_csr_d(p, &rows, &cols, &nnz, &row_ptr, &col_ind, &values),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_precond_ilu0_create export");
    ASSERT_EQ_INT(rows, 2, "fb_sparse_precond_ilu0_create rows");
    ASSERT_EQ_INT(cols, 2, "fb_sparse_precond_ilu0_create cols");
    ASSERT_EQ_INT(nnz, 2, "fb_sparse_precond_ilu0_create nnz");
    ASSERT_EQ_DBL(values[0], 1.5, 1e-12, "fb_sparse_precond_ilu0_create values[0]");
    ASSERT_EQ_DBL(values[1], -2.0, 1e-12, "fb_sparse_precond_ilu0_create values[1]");
    fb_sparse_destroy(p);
    fb_sparse_destroy(a);
}

static void test_fb_sparse_precond_ilu0_create_rejects_null_output(void) {
    TEST_CASE("fb_sparse_precond_ilu0_create rejects NULL output");

    fb_sparse_mat_t *a = make_sparse_d_diag();
    ASSERT_TRUE(a != NULL, "fb_sparse_precond_ilu0_create invalid input created");
    if (!a) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_precond_ilu0_create(NULL, a), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_precond_ilu0_create NULL output");
    fb_sparse_destroy(a);
}

int main(void) {
    TEST_SUITE("fb_sparse_precond_ilu0_create_basic");
    test_fb_sparse_precond_ilu0_create_copies_matrix();
    test_fb_sparse_precond_ilu0_create_rejects_null_output();
    print_test_summary("fb_sparse_precond_ilu0_create_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
