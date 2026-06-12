#include "fb_sparse.h"
#include "test_common.h"

#include <stdlib.h>
#include <string.h>

static fb_sparse_mat_t *make_diag_c(float _Complex diag_value) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(3 * sizeof(int));
    float _Complex *values = (float _Complex *)malloc(3 * sizeof(float _Complex));
    if (!row_ptr || !col_ind || !values) {
        free(row_ptr);
        free(col_ind);
        free(values);
        return NULL;
    }

    int rp[4] = {0, 1, 2, 3};
    int ci[3] = {0, 1, 2};
    float _Complex vs[3] = {diag_value, diag_value, diag_value};
    memcpy(row_ptr, rp, sizeof(rp));
    memcpy(col_ind, ci, sizeof(ci));
    memcpy(values, vs, sizeof(vs));

    fb_sparse_mat_t *mat = NULL;
    fb_sparse_c_create_csr(&mat, 3, 3, 3, row_ptr, col_ind, values);
    return mat;
}

static void test_fb_sparse_bicgstab_c_solves_complex_system(void) {
    TEST_CASE("fb_sparse_bicgstab_c solves a trivial complex system");

    fb_sparse_mat_t *mat = make_diag_c(4.0f);
    float _Complex x[3] = {0.0f, 0.0f, 0.0f};
    const float _Complex b[3] = {4.0f, 4.0f, 4.0f};
    int iters = 0;
    float resid = 0.0f;

    ASSERT_TRUE(mat != NULL, "fb_sparse_bicgstab_c matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_bicgstab_c(mat, 3, x, b, 100, 1e-6f, &iters, &resid), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_bicgstab_c status");
    ASSERT_EQ_FLT(crealf(x[0]), 1.0f, 1e-4f, "fb_sparse_bicgstab_c real x[0]");
    ASSERT_EQ_FLT(crealf(x[1]), 1.0f, 1e-4f, "fb_sparse_bicgstab_c real x[1]");
    ASSERT_EQ_FLT(crealf(x[2]), 1.0f, 1e-4f, "fb_sparse_bicgstab_c real x[2]");
    ASSERT_EQ_FLT(cimagf(x[0]), 0.0f, 1e-4f, "fb_sparse_bicgstab_c imag x[0]");
    ASSERT_EQ_FLT(cimagf(x[1]), 0.0f, 1e-4f, "fb_sparse_bicgstab_c imag x[1]");
    ASSERT_EQ_FLT(cimagf(x[2]), 0.0f, 1e-4f, "fb_sparse_bicgstab_c imag x[2]");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_bicgstab_c_rejects_null_matrix(void) {
    TEST_CASE("fb_sparse_bicgstab_c rejects NULL matrix");

    float _Complex x[1] = {0.0f};
    const float _Complex b[1] = {1.0f};
    ASSERT_EQ_INT((int)fb_sparse_bicgstab_c(NULL, 1, x, b, 10, 1e-4f, NULL, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_bicgstab_c NULL matrix");
}

int main(void) {
    TEST_SUITE("fb_sparse_bicgstab_c_basic");
    test_fb_sparse_bicgstab_c_solves_complex_system();
    test_fb_sparse_bicgstab_c_rejects_null_matrix();
    print_test_summary("fb_sparse_bicgstab_c_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
