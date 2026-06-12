#include "fb_sparse.h"
#include "test_common.h"

#define MAKE_CFLOAT(r, i) (__builtin_complex((float)(r), (float)(i)))

static fb_sparse_mat_t *make_sparse_c_diag(float _Complex a0, float _Complex a1) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    float _Complex values[2] = {a0, a1};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_c_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return status == FB_STATUS_SUCCESS ? mat : NULL;
}

static void test_fb_sparse_add_c_combines_diagonal_values(void) {
    TEST_CASE("fb_sparse_add_c combines diagonal values");

    fb_sparse_mat_t *a = make_sparse_c_diag(MAKE_CFLOAT(1.0F, 2.0F), MAKE_CFLOAT(3.0F, 4.0F));
    fb_sparse_mat_t *b = make_sparse_c_diag(MAKE_CFLOAT(5.0F, 6.0F), MAKE_CFLOAT(7.0F, 8.0F));
    fb_sparse_mat_t *out = NULL;
    int rows = 0;
    int cols = 0;
    int nnz = 0;
    int *row_ptr = NULL;
    int *col_ind = NULL;
    void *values_void = NULL;
    float _Complex *values = NULL;

    ASSERT_TRUE(a != NULL, "fb_sparse_add_c A created");
    ASSERT_TRUE(b != NULL, "fb_sparse_add_c B created");
    if (!a || !b) {
        fb_sparse_destroy(a);
        fb_sparse_destroy(b);
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_add_c(&out, MAKE_CFLOAT(1.0F, 0.0F), a, MAKE_CFLOAT(1.0F, 0.0F), b),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_add_c status");
    ASSERT_TRUE(out != NULL, "fb_sparse_add_c output created");
    ASSERT_EQ_INT((int)fb_sparse_export(out, &rows, &cols, &nnz, &row_ptr, &col_ind, &values_void),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_add_c export status");
    values = (float _Complex *)values_void;
    ASSERT_EQ_INT(rows, 2, "fb_sparse_add_c rows");
    ASSERT_EQ_INT(cols, 2, "fb_sparse_add_c cols");
    ASSERT_EQ_INT(nnz, 2, "fb_sparse_add_c nnz");
    ASSERT_EQ_INT(row_ptr[0], 0, "fb_sparse_add_c row_ptr[0]");
    ASSERT_EQ_INT(row_ptr[1], 1, "fb_sparse_add_c row_ptr[1]");
    ASSERT_EQ_INT(row_ptr[2], 2, "fb_sparse_add_c row_ptr[2]");
    ASSERT_EQ_INT(col_ind[0], 0, "fb_sparse_add_c col_ind[0]");
    ASSERT_EQ_INT(col_ind[1], 1, "fb_sparse_add_c col_ind[1]");
    ASSERT_EQ_FLT(crealf(values[0]), 6.0F, 1e-6F, "fb_sparse_add_c value[0].real");
    ASSERT_EQ_FLT(cimagf(values[0]), 8.0F, 1e-6F, "fb_sparse_add_c value[0].imag");
    ASSERT_EQ_FLT(crealf(values[1]), 10.0F, 1e-6F, "fb_sparse_add_c value[1].real");
    ASSERT_EQ_FLT(cimagf(values[1]), 12.0F, 1e-6F, "fb_sparse_add_c value[1].imag");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
    fb_sparse_destroy(out);
}

static void test_fb_sparse_add_c_rejects_null_output_pointer(void) {
    TEST_CASE("fb_sparse_add_c rejects NULL output pointer");

    fb_sparse_mat_t *a = make_sparse_c_diag(MAKE_CFLOAT(1.0F, 0.0F), MAKE_CFLOAT(2.0F, 0.0F));
    fb_sparse_mat_t *b = make_sparse_c_diag(MAKE_CFLOAT(3.0F, 0.0F), MAKE_CFLOAT(4.0F, 0.0F));

    ASSERT_TRUE(a != NULL, "fb_sparse_add_c null-output A created");
    ASSERT_TRUE(b != NULL, "fb_sparse_add_c null-output B created");
    if (a && b) {
        ASSERT_EQ_INT((int)fb_sparse_add_c(NULL, MAKE_CFLOAT(1.0F, 0.0F), a, MAKE_CFLOAT(1.0F, 0.0F), b),
                      (int)FB_STATUS_INVALID_ARG, "fb_sparse_add_c rejects NULL output");
    }

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

int main(void) {
    TEST_SUITE("fb_sparse_add_c_basic");
    test_fb_sparse_add_c_combines_diagonal_values();
    test_fb_sparse_add_c_rejects_null_output_pointer();
    print_test_summary("fb_sparse_add_c_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
