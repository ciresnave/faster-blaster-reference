#include "fb_sparse.h"
#include "test_common.h"

#include <stdlib.h>
#include <string.h>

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

static void test_fb_sparse_minres_s_solves_float_system(void) {
    TEST_CASE("fb_sparse_minres_s solves a trivial float system");

    fb_sparse_mat_t *mat = make_diag_s(2.0F);
    float x[3] = {0.0F, 0.0F, 0.0F};
    const float b[3] = {2.0F, 2.0F, 2.0F};
    int iters = 0;
    float resid = 0.0F;

    ASSERT_TRUE(mat != NULL, "fb_sparse_minres_s matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_minres_s(mat, 3, x, b, 100, 1.0E-8F, &iters, &resid),
                  (int)FB_STATUS_SUCCESS, "fb_sparse_minres_s status");
    ASSERT_EQ_FLT(x[0], 1.0F, 1.0E-4F, "fb_sparse_minres_s x[0]");
    ASSERT_EQ_FLT(x[1], 1.0F, 1.0E-4F, "fb_sparse_minres_s x[1]");
    ASSERT_EQ_FLT(x[2], 1.0F, 1.0E-4F, "fb_sparse_minres_s x[2]");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_minres_s_rejects_null_matrix(void) {
    TEST_CASE("fb_sparse_minres_s rejects NULL matrix");

    float x[1] = {0.0F};
    const float b[1] = {1.0F};
    ASSERT_EQ_INT((int)fb_sparse_minres_s(NULL, 1, x, b, 10, 1.0E-4F, NULL, NULL),
                  (int)FB_STATUS_INVALID_ARG, "fb_sparse_minres_s NULL matrix");
}

int main(void) {
    TEST_SUITE("fb_sparse_minres_s_basic");
    test_fb_sparse_minres_s_solves_float_system();
    test_fb_sparse_minres_s_rejects_null_matrix();
    print_test_summary("fb_sparse_minres_s_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
