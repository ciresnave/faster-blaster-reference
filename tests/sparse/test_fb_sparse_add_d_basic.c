#include "fb_sparse.h"
#include "test_common.h"

static fb_sparse_mat_t *make_sparse_d_diag(double a0, double a1) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    double values[2] = {a0, a1};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_d_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return status == FB_STATUS_SUCCESS ? mat : NULL;
}

static void test_fb_sparse_add_d_combines_diagonal_values(void) {
    TEST_CASE("fb_sparse_add_d combines diagonal values");

    fb_sparse_mat_t *a = make_sparse_d_diag(1.0, 2.0);
    fb_sparse_mat_t *b = make_sparse_d_diag(3.0, 4.0);
    fb_sparse_mat_t *out = NULL;
    int rows = 0;
    int cols = 0;
    int nnz = 0;
    int *row_ptr = NULL;
    int *col_ind = NULL;
    double *values = NULL;

    ASSERT_TRUE(a != NULL, "fb_sparse_add_d A created");
    ASSERT_TRUE(b != NULL, "fb_sparse_add_d B created");
    if (!a || !b) {
        fb_sparse_destroy(a);
        fb_sparse_destroy(b);
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_add_d(&out, 2.0, a, 1.0, b), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_add_d status");
    ASSERT_TRUE(out != NULL, "fb_sparse_add_d output created");
    ASSERT_EQ_INT((int)fb_sparse_export_csr_d(out, &rows, &cols, &nnz, &row_ptr, &col_ind, &values),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_add_d export status");
    ASSERT_EQ_INT(rows, 2, "fb_sparse_add_d rows");
    ASSERT_EQ_INT(cols, 2, "fb_sparse_add_d cols");
    ASSERT_EQ_INT(nnz, 2, "fb_sparse_add_d nnz");
    ASSERT_EQ_INT(row_ptr[0], 0, "fb_sparse_add_d row_ptr[0]");
    ASSERT_EQ_INT(row_ptr[1], 1, "fb_sparse_add_d row_ptr[1]");
    ASSERT_EQ_INT(row_ptr[2], 2, "fb_sparse_add_d row_ptr[2]");
    ASSERT_EQ_INT(col_ind[0], 0, "fb_sparse_add_d col_ind[0]");
    ASSERT_EQ_INT(col_ind[1], 1, "fb_sparse_add_d col_ind[1]");
    ASSERT_EQ_DBL(values[0], 5.0, 1e-12, "fb_sparse_add_d value[0]");
    ASSERT_EQ_DBL(values[1], 8.0, 1e-12, "fb_sparse_add_d value[1]");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
    fb_sparse_destroy(out);
}

static void test_fb_sparse_add_d_rejects_null_output_pointer(void) {
    TEST_CASE("fb_sparse_add_d rejects NULL output pointer");

    fb_sparse_mat_t *a = make_sparse_d_diag(1.0, 2.0);
    fb_sparse_mat_t *b = make_sparse_d_diag(3.0, 4.0);

    ASSERT_TRUE(a != NULL, "fb_sparse_add_d null-output A created");
    ASSERT_TRUE(b != NULL, "fb_sparse_add_d null-output B created");
    if (a && b) {
        ASSERT_EQ_INT((int)fb_sparse_add_d(NULL, 1.0, a, 1.0, b), (int)FB_STATUS_INVALID_ARG,
                      "fb_sparse_add_d rejects NULL output");
    }

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

int main(void) {
    TEST_SUITE("fb_sparse_add_d_basic");
    test_fb_sparse_add_d_combines_diagonal_values();
    test_fb_sparse_add_d_rejects_null_output_pointer();
    print_test_summary("fb_sparse_add_d_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
