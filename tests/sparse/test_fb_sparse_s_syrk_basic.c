#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>
#include <string.h>

static void assert_float_matrix_close(const float *actual, const float *expected, int rows, int cols, int ld,
                                      float tol, const char *name) {
    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            char label[128];
            snprintf(label, sizeof(label), "%s[%d,%d]", name, row, col);
            ASSERT_EQ_FLT(actual[row + (col * ld)], expected[row + (col * ld)], tol, label);
        }
    }
}

static void ref_s_syrk(const float *a, int rows, int cols, fb_sparse_operation_t op, float alpha, float beta,
                       const float *c_in, float *c_out, int ld) {
    int n = (op == FB_SPARSE_NON_TRANSPOSE) ? rows : cols;
    int inner = (op == FB_SPARSE_NON_TRANSPOSE) ? cols : rows;

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row <= col; ++row) {
            float dot = 0.0F;
            for (int k = 0; k < inner; ++k) {
                float lhs = (op == FB_SPARSE_NON_TRANSPOSE) ? a[(row * cols) + k] : a[(k * cols) + row];
                float rhs = (op == FB_SPARSE_NON_TRANSPOSE) ? a[(col * cols) + k] : a[(k * cols) + col];
                dot += lhs * rhs;
            }
            float updated = (beta * c_in[row + (col * ld)]) + (alpha * dot);
            c_out[row + (col * ld)] = updated;
            if (row != col) {
                c_out[col + (row * ld)] = updated;
            }
        }
    }
}

static fb_sparse_mat_t *make_sparse_s_matrix(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 2, 1, 2};
    float values[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_s_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_s_syrk_transpose_values(void) {
    const float dense_a[6] = {1.0F, 0.0F, 2.0F, 0.0F, 3.0F, 4.0F};
    float c_initial[9] = {2.0F, 1.0F, -1.0F, 1.0F, 3.0F, 0.5F, -1.0F, 0.5F, 4.0F};
    float expected[9] = {0.0F};
    float actual[9] = {0.0F};
    float alpha = 0.5F;
    float beta = 0.25F;
    fb_sparse_mat_t *mat = make_sparse_s_matrix();

    ASSERT_TRUE(mat != NULL, "make_sparse_s_matrix non-null");

    ref_s_syrk(dense_a, 2, 3, FB_SPARSE_TRANSPOSE, alpha, beta, c_initial, expected, 3);
    memcpy(actual, c_initial, sizeof(actual));

    fb_status_t status = fb_sparse_s_syrk(mat, FB_SPARSE_FILL_LOWER, FB_SPARSE_TRANSPOSE, alpha, beta, actual, 3);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "s_syrk transpose status");
    assert_float_matrix_close(actual, expected, 3, 3, 3, 1e-5F, "s_syrk transpose");

    fb_sparse_destroy(mat);
}

static void test_fb_sparse_s_syrk_invalid_ldc_rejected(void) {
    float actual[9] = {2.0F, 1.0F, -1.0F, 1.0F, 3.0F, 0.5F, -1.0F, 0.5F, 4.0F};
    float original[9] = {2.0F, 1.0F, -1.0F, 1.0F, 3.0F, 0.5F, -1.0F, 0.5F, 4.0F};
    fb_sparse_mat_t *mat = make_sparse_s_matrix();

    ASSERT_TRUE(mat != NULL, "make_sparse_s_matrix for invalid ldc non-null");

    fb_status_t status = fb_sparse_s_syrk(mat, FB_SPARSE_FILL_LOWER, FB_SPARSE_TRANSPOSE, 0.5F, 0.25F, actual, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "s_syrk invalid ldc rejected");
    assert_float_matrix_close(actual, original, 3, 3, 3, 1e-6F, "s_syrk unchanged");

    fb_sparse_destroy(mat);
}

int main(void) {
    printf("=== fb_sparse_s_syrk basic tests ===\n");
    test_fb_sparse_s_syrk_transpose_values();
    test_fb_sparse_s_syrk_invalid_ldc_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
