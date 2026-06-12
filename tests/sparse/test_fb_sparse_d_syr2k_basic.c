#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>
#include <string.h>

static void assert_double_matrix_close(const double *actual, const double *expected, int rows, int cols, int ld,
                                       double tol, const char *name) {
    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            char label[128];
            snprintf(label, sizeof(label), "%s[%d,%d]", name, row, col);
            ASSERT_EQ_DBL(actual[row + (col * ld)], expected[row + (col * ld)], tol, label);
        }
    }
}

static void ref_d_syr2k(const double *a, const double *b, int rows, int cols, double alpha, double beta,
                        const double *c_in, double *c_out, int ldC) {
    for (int col = 0; col < rows; ++col) {
        for (int row = 0; row <= col; ++row) {
            double dot_ab = 0.0;
            double dot_ba = 0.0;
            for (int k = 0; k < cols; ++k) {
                dot_ab += a[(row * cols) + k] * b[(col * cols) + k];
                dot_ba += b[(row * cols) + k] * a[(col * cols) + k];
            }
            double updated = (beta * c_in[row + (col * ldC)]) + (alpha * (dot_ab + dot_ba));
            c_out[row + (col * ldC)] = updated;
            if (row != col) {
                c_out[col + (row * ldC)] = updated;
            }
        }
    }
}

static fb_sparse_mat_t *make_sparse_d_a(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 2, 1, 2};
    double values[4] = {1.0, 2.0, 3.0, 4.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_d_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_d_b(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 1, 0, 2};
    double values[4] = {2.0, -1.0, 1.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_d_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_d_bad_shape(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    double values[3] = {1.0, 2.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_d_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_d_syr2k_values(void) {
    const double dense_a[6] = {1.0, 0.0, 2.0, 0.0, 3.0, 4.0};
    const double dense_b[6] = {2.0, -1.0, 0.0, 1.0, 0.0, 3.0};
    double c_initial[4] = {1.0, 0.5, 0.5, 2.0};
    double expected[4] = {0.0};
    double actual[4] = {0.0};
    fb_sparse_mat_t *a = make_sparse_d_a();
    fb_sparse_mat_t *b = make_sparse_d_b();

    ASSERT_TRUE(a != NULL, "make_sparse_d_a non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_d_b non-null");

    ref_d_syr2k(dense_a, dense_b, 2, 3, 0.5, 0.25, c_initial, expected, 2);
    memcpy(actual, c_initial, sizeof(actual));

    fb_status_t status = fb_sparse_d_syr2k(a, b, FB_SPARSE_FILL_LOWER, 0.5, 0.25, actual, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "d_syr2k values status");
    assert_double_matrix_close(actual, expected, 2, 2, 2, 1e-12, "d_syr2k values");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

static void test_fb_sparse_d_syr2k_shape_mismatch_rejected(void) {
    double actual[4] = {1.0, 0.0, 0.0, 1.0};
    double original[4] = {1.0, 0.0, 0.0, 1.0};
    fb_sparse_mat_t *a = make_sparse_d_a();
    fb_sparse_mat_t *b = make_sparse_d_bad_shape();

    ASSERT_TRUE(a != NULL, "make_sparse_d_a for mismatch non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_d_bad_shape non-null");

    fb_status_t status = fb_sparse_d_syr2k(a, b, FB_SPARSE_FILL_UPPER, 1.0, 0.5, actual, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "d_syr2k shape mismatch rejected");
    assert_double_matrix_close(actual, original, 2, 2, 2, 1e-12, "d_syr2k unchanged");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

int main(void) {
    printf("=== fb_sparse_d_syr2k basic tests ===\n");
    test_fb_sparse_d_syr2k_values();
    test_fb_sparse_d_syr2k_shape_mismatch_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
