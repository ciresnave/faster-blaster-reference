#include "fb_sparse.h"
#include "test_common.h"

#define MAKE_CDOUBLE(r, i) (__builtin_complex((double)(r), (double)(i)))

static fb_sparse_mat_t *make_sparse_z_diag(double _Complex a0, double _Complex a1) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    double _Complex values[2] = {a0, a1};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_z_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return status == FB_STATUS_SUCCESS ? mat : NULL;
}

static void test_fb_sparse_add_z_combines_diagonal_values(void) {
    TEST_CASE("fb_sparse_add_z combines diagonal values");

    fb_sparse_mat_t *a = make_sparse_z_diag(MAKE_CDOUBLE(1.0, -1.0), MAKE_CDOUBLE(2.0, 0.5));
    fb_sparse_mat_t *b = make_sparse_z_diag(MAKE_CDOUBLE(0.5, 1.0), MAKE_CDOUBLE(-2.0, 2.0));
    fb_sparse_mat_t *out = NULL;
    int rows = 0;
    int cols = 0;
    int nnz = 0;
    int *row_ptr = NULL;
    int *col_ind = NULL;
    void *values_void = NULL;
    double _Complex *values = NULL;

    ASSERT_TRUE(a != NULL, "fb_sparse_add_z A created");
    ASSERT_TRUE(b != NULL, "fb_sparse_add_z B created");
    if (!a || !b) {
        fb_sparse_destroy(a);
        fb_sparse_destroy(b);
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_add_z(&out, MAKE_CDOUBLE(1.0, 0.0), a, MAKE_CDOUBLE(1.0, 0.0), b),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_add_z status");
    ASSERT_TRUE(out != NULL, "fb_sparse_add_z output created");
    ASSERT_EQ_INT((int)fb_sparse_export(out, &rows, &cols, &nnz, &row_ptr, &col_ind, &values_void),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_add_z export status");
    values = (double _Complex *)values_void;
    ASSERT_EQ_INT(rows, 2, "fb_sparse_add_z rows");
    ASSERT_EQ_INT(cols, 2, "fb_sparse_add_z cols");
    ASSERT_EQ_INT(nnz, 2, "fb_sparse_add_z nnz");
    ASSERT_EQ_INT(row_ptr[0], 0, "fb_sparse_add_z row_ptr[0]");
    ASSERT_EQ_INT(row_ptr[1], 1, "fb_sparse_add_z row_ptr[1]");
    ASSERT_EQ_INT(row_ptr[2], 2, "fb_sparse_add_z row_ptr[2]");
    ASSERT_EQ_INT(col_ind[0], 0, "fb_sparse_add_z col_ind[0]");
    ASSERT_EQ_INT(col_ind[1], 1, "fb_sparse_add_z col_ind[1]");
    ASSERT_EQ_DBL(creal(values[0]), 1.5, 1e-12, "fb_sparse_add_z value[0].real");
    ASSERT_EQ_DBL(cimag(values[0]), 0.0, 1e-12, "fb_sparse_add_z value[0].imag");
    ASSERT_EQ_DBL(creal(values[1]), 0.0, 1e-12, "fb_sparse_add_z value[1].real");
    ASSERT_EQ_DBL(cimag(values[1]), 2.5, 1e-12, "fb_sparse_add_z value[1].imag");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
    fb_sparse_destroy(out);
}

static void test_fb_sparse_add_z_rejects_null_output_pointer(void) {
    TEST_CASE("fb_sparse_add_z rejects NULL output pointer");

    fb_sparse_mat_t *a = make_sparse_z_diag(MAKE_CDOUBLE(1.0, 0.0), MAKE_CDOUBLE(2.0, 0.0));
    fb_sparse_mat_t *b = make_sparse_z_diag(MAKE_CDOUBLE(3.0, 0.0), MAKE_CDOUBLE(4.0, 0.0));

    ASSERT_TRUE(a != NULL, "fb_sparse_add_z null-output A created");
    ASSERT_TRUE(b != NULL, "fb_sparse_add_z null-output B created");
    if (a && b) {
        ASSERT_EQ_INT((int)fb_sparse_add_z(NULL, MAKE_CDOUBLE(1.0, 0.0), a, MAKE_CDOUBLE(1.0, 0.0), b),
                      (int)FB_STATUS_INVALID_ARG, "fb_sparse_add_z rejects NULL output");
    }

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

int main(void) {
    TEST_SUITE("fb_sparse_add_z_basic");
    test_fb_sparse_add_z_combines_diagonal_values();
    test_fb_sparse_add_z_rejects_null_output_pointer();
    print_test_summary("fb_sparse_add_z_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
