#include "../test_common.h"

typedef int sparse_status_t;
typedef int sparse_operation_t;
typedef int sparse_index_base_t;

typedef struct {
    int type;
    int mode;
    int diag;
} matrix_descr;

typedef struct fb_mkl_sparse_matrix *sparse_matrix_t;

enum {
    SPARSE_STATUS_SUCCESS = 0,
    SPARSE_STATUS_INVALID_VALUE = 3
};

enum {
    SPARSE_INDEX_BASE_ZERO = 0,
    SPARSE_INDEX_BASE_ONE = 1
};

enum {
    SPARSE_OPERATION_NON_TRANSPOSE = 10,
    SPARSE_OPERATION_TRANSPOSE = 11
};

extern sparse_status_t mkl_sparse_s_create_csr(sparse_matrix_t *a, sparse_index_base_t indexing, int rows, int cols,
                                               int *rows_start, int *rows_end, int *col_indx, float *values);
extern sparse_status_t mkl_sparse_s_mv(sparse_operation_t operation, float alpha, sparse_matrix_t a,
                                       matrix_descr descr, const float *x, float beta, float *y);

static void test_sparse_zero_based(void) {
    TEST_CASE("mkl_sparse_s_create_csr + mkl_sparse_s_mv (zero-based)");

    int rows_start[2] = {0, 2};
    int rows_end[2] = {2, 4};
    int col_indx[4] = {0, 1, 0, 1};
    float values[4] = {1.0F, 2.0F, 3.0F, 4.0F};

    sparse_matrix_t handle = NULL;
    sparse_status_t status = mkl_sparse_s_create_csr(&handle, SPARSE_INDEX_BASE_ZERO, 2, 2, rows_start, rows_end,
                                                     col_indx, values);
    ASSERT_EQ_INT(status, SPARSE_STATUS_SUCCESS, "mkl_sparse_s_create_csr zero-based");
    ASSERT_TRUE(handle != NULL, "sparse handle non-null");

    matrix_descr descr = {0, 0, 0};

    float x[2] = {1.0F, 1.0F};
    float y[2] = {0.0F, 0.0F};
    status = mkl_sparse_s_mv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0F, handle, descr, x, 0.0F, y);
    ASSERT_EQ_INT(status, SPARSE_STATUS_SUCCESS, "mkl_sparse_s_mv non-transpose status");
    ASSERT_TRUE(compare_float_array(y, (float[2]){3.0F, 7.0F}, 2, 1e-6F), "mkl_sparse_s_mv non-transpose result");

    float xt[2] = {1.0F, 1.0F};
    float yt[2] = {0.0F, 0.0F};
    status = mkl_sparse_s_mv(SPARSE_OPERATION_TRANSPOSE, 1.0F, handle, descr, xt, 0.0F, yt);
    ASSERT_EQ_INT(status, SPARSE_STATUS_SUCCESS, "mkl_sparse_s_mv transpose status");
    ASSERT_TRUE(compare_float_array(yt, (float[2]){4.0F, 6.0F}, 2, 1e-6F), "mkl_sparse_s_mv transpose result");
}

static void test_sparse_one_based(void) {
    TEST_CASE("mkl_sparse_s_create_csr + mkl_sparse_s_mv (one-based)");

    int rows_start[2] = {1, 3};
    int rows_end[2] = {3, 5};
    int col_indx[4] = {1, 2, 1, 2};
    float values[4] = {1.0F, 2.0F, 3.0F, 4.0F};

    sparse_matrix_t handle = NULL;
    sparse_status_t status = mkl_sparse_s_create_csr(&handle, SPARSE_INDEX_BASE_ONE, 2, 2, rows_start, rows_end,
                                                     col_indx, values);
    ASSERT_EQ_INT(status, SPARSE_STATUS_SUCCESS, "mkl_sparse_s_create_csr one-based");
    ASSERT_TRUE(handle != NULL, "sparse handle one-based non-null");

    matrix_descr descr = {0, 0, 0};
    float x[2] = {1.0F, 1.0F};
    float y[2] = {0.0F, 0.0F};
    status = mkl_sparse_s_mv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0F, handle, descr, x, 0.0F, y);
    ASSERT_EQ_INT(status, SPARSE_STATUS_SUCCESS, "mkl_sparse_s_mv one-based status");
    ASSERT_TRUE(compare_float_array(y, (float[2]){3.0F, 7.0F}, 2, 1e-6F), "mkl_sparse_s_mv one-based result");
}

static void test_sparse_invalid_inputs(void) {
    TEST_CASE("mkl_sparse_s_create_csr invalid input handling");

    sparse_status_t status = mkl_sparse_s_create_csr(NULL, SPARSE_INDEX_BASE_ZERO, 2, 2, NULL, NULL, NULL, NULL);
    ASSERT_EQ_INT(status, SPARSE_STATUS_INVALID_VALUE, "mkl_sparse_s_create_csr invalid args");
}

int main(void) {
    TEST_SUITE("mkl_sparse_ext_basic");
    test_sparse_zero_based();
    test_sparse_one_based();
    test_sparse_invalid_inputs();
    print_test_summary("mkl_sparse_ext_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
