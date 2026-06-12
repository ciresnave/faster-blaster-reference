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

static void ref_d_syrk(const double *a, int rows, int cols, fb_sparse_operation_t op, double alpha, double beta,
                       const double *c_in, double *c_out, int ld) {
    int n = (op == FB_SPARSE_NON_TRANSPOSE) ? rows : cols;
    int inner = (op == FB_SPARSE_NON_TRANSPOSE) ? cols : rows;

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row <= col; ++row) {
            double dot = 0.0;
            for (int k = 0; k < inner; ++k) {
                double lhs = (op == FB_SPARSE_NON_TRANSPOSE) ? a[(row * cols) + k] : a[(k * cols) + row];
                double rhs = (op == FB_SPARSE_NON_TRANSPOSE) ? a[(col * cols) + k] : a[(k * cols) + col];
                dot += lhs * rhs;
            }
            double updated = (beta * c_in[row + (col * ld)]) + (alpha * dot);
            c_out[row + (col * ld)] = updated;
            if (row != col) {
                c_out[col + (row * ld)] = updated;
            }
        }
    }
}

static fb_sparse_mat_t *make_sparse_d_matrix(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 2, 1, 2};
    double values[4] = {1.0, 2.0, 3.0, 4.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_d_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_d_syrk_conj_transpose_values(void) {
    const double dense_a[6] = {1.0, 0.0, 2.0, 0.0, 3.0, 4.0};
    double c_initial[9] = {2.0, 1.0, -1.0, 1.0, 3.0, 0.5, -1.0, 0.5, 4.0};
    double expected[9] = {0.0};
    double actual[9] = {0.0};
    double alpha = 1.25;
    double beta = 0.5;
    fb_sparse_mat_t *mat = make_sparse_d_matrix();

    ASSERT_TRUE(mat != NULL, "make_sparse_d_matrix non-null");

    ref_d_syrk(dense_a, 2, 3, FB_SPARSE_TRANSPOSE, alpha, beta, c_initial, expected, 3);
    memcpy(actual, c_initial, sizeof(actual));

    fb_status_t status = fb_sparse_d_syrk(mat, FB_SPARSE_FILL_UPPER, FB_SPARSE_CONJUGATE_TRANSPOSE, alpha, beta,
                                          actual, 3);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "d_syrk conj-transpose status");
    assert_double_matrix_close(actual, expected, 3, 3, 3, 1e-12, "d_syrk conj-transpose");

    fb_sparse_destroy(mat);
}

static void test_fb_sparse_d_syrk_invalid_ldc_rejected(void) {
    double actual[9] = {2.0, 1.0, -1.0, 1.0, 3.0, 0.5, -1.0, 0.5, 4.0};
    double original[9] = {2.0, 1.0, -1.0, 1.0, 3.0, 0.5, -1.0, 0.5, 4.0};
    fb_sparse_mat_t *mat = make_sparse_d_matrix();

    ASSERT_TRUE(mat != NULL, "make_sparse_d_matrix for invalid ldc non-null");

    fb_status_t status = fb_sparse_d_syrk(mat, FB_SPARSE_FILL_UPPER, FB_SPARSE_CONJUGATE_TRANSPOSE, 1.25, 0.5,
                                          actual, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "d_syrk invalid ldc rejected");
    assert_double_matrix_close(actual, original, 3, 3, 3, 1e-12, "d_syrk unchanged");

    fb_sparse_destroy(mat);
}

int main(void) {
    printf("=== fb_sparse_d_syrk basic tests ===\n");
    test_fb_sparse_d_syrk_conj_transpose_values();
    test_fb_sparse_d_syrk_invalid_ldc_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
