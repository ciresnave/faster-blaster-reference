#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>

static fb_sparse_mat_t *make_sparse_d_lower_sm(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    double values[3] = {2.0, 1.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_d_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_d_nonsquare_sm(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    double values[3] = {2.0, 1.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_d_create_coo(&mat, 2, 3, 3, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void assert_double_matrix_eq(const double *actual, const double *expected, int rows, int cols, int ld,
                                    double tol, const char *name) {
    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            char label[128];
            snprintf(label, sizeof(label), "%s[%d,%d]", name, row, col);
            ASSERT_EQ_DBL(actual[row + (col * ld)], expected[row + (col * ld)], tol, label);
        }
    }
}

static void test_fb_sparse_d_sm_values(void) {
    double b[4] = {2.0, 7.0, 4.0, -1.0};
    double actual[4] = {0.0, 0.0, 0.0, 0.0};
    double expected[4] = {1.0, 2.0, 2.0, -1.0};
    fb_sparse_mat_t *mat = make_sparse_d_lower_sm();

    ASSERT_TRUE(mat != NULL, "make_sparse_d_lower_sm non-null");

    fb_status_t status = fb_sparse_d_sm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 2,
                                        1.0, b, 2, actual, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "d_sm values status");
    assert_double_matrix_eq(actual, expected, 2, 2, 2, 1e-12, "d_sm values");

    fb_sparse_destroy(mat);
}

static void test_fb_sparse_d_sm_nonsquare_rejected(void) {
    double b[2] = {2.0, 7.0};
    double actual[2] = {9.0, -3.0};
    fb_sparse_mat_t *mat = make_sparse_d_nonsquare_sm();

    ASSERT_TRUE(mat != NULL, "make_sparse_d_nonsquare_sm non-null");

    fb_status_t status = fb_sparse_d_sm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1,
                                        1.0, b, 2, actual, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "d_sm nonsquare rejected");
    ASSERT_EQ_DBL(actual[0], 9.0, 1e-12, "d_sm unchanged[0]");
    ASSERT_EQ_DBL(actual[1], -3.0, 1e-12, "d_sm unchanged[1]");

    fb_sparse_destroy(mat);
}

int main(void) {
    printf("=== fb_sparse_d_sm basic tests ===\n");
    test_fb_sparse_d_sm_values();
    test_fb_sparse_d_sm_nonsquare_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}