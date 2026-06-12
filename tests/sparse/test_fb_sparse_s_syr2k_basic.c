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

static void ref_s_syr2k(const float *a, const float *b, int rows, int cols, float alpha, float beta,
                        const float *c_in, float *c_out, int ldC) {
    for (int col = 0; col < rows; ++col) {
        for (int row = 0; row <= col; ++row) {
            float dot_ab = 0.0F;
            float dot_ba = 0.0F;
            for (int k = 0; k < cols; ++k) {
                dot_ab += a[(row * cols) + k] * b[(col * cols) + k];
                dot_ba += b[(row * cols) + k] * a[(col * cols) + k];
            }
            float updated = (beta * c_in[row + (col * ldC)]) + (alpha * (dot_ab + dot_ba));
            c_out[row + (col * ldC)] = updated;
            if (row != col) {
                c_out[col + (row * ldC)] = updated;
            }
        }
    }
}

static fb_sparse_mat_t *make_sparse_s_a(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 2, 1, 2};
    float values[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_s_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_s_b(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 1, 0, 2};
    float values[4] = {2.0F, -1.0F, 1.0F, 3.0F};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_s_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_s_syr2k_values(void) {
    const float dense_a[6] = {1.0F, 0.0F, 2.0F, 0.0F, 3.0F, 4.0F};
    const float dense_b[6] = {2.0F, -1.0F, 0.0F, 1.0F, 0.0F, 3.0F};
    float c_initial[4] = {1.0F, 0.5F, 0.5F, 2.0F};
    float expected[4] = {0.0F};
    float actual[4] = {0.0F};
    fb_sparse_mat_t *a = make_sparse_s_a();
    fb_sparse_mat_t *b = make_sparse_s_b();

    ASSERT_TRUE(a != NULL, "make_sparse_s_a non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_s_b non-null");

    ref_s_syr2k(dense_a, dense_b, 2, 3, 0.5F, 0.25F, c_initial, expected, 2);
    memcpy(actual, c_initial, sizeof(actual));

    fb_status_t status = fb_sparse_s_syr2k(a, b, FB_SPARSE_FILL_LOWER, 0.5F, 0.25F, actual, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "s_syr2k values status");
    assert_float_matrix_close(actual, expected, 2, 2, 2, 1e-5F, "s_syr2k values");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

static void test_fb_sparse_s_syr2k_invalid_ldc_rejected(void) {
    float actual[4] = {1.0F, 0.5F, 0.5F, 2.0F};
    float original[4] = {1.0F, 0.5F, 0.5F, 2.0F};
    fb_sparse_mat_t *a = make_sparse_s_a();
    fb_sparse_mat_t *b = make_sparse_s_b();

    ASSERT_TRUE(a != NULL, "make_sparse_s_a for invalid ldc non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_s_b for invalid ldc non-null");

    fb_status_t status = fb_sparse_s_syr2k(a, b, FB_SPARSE_FILL_LOWER, 0.5F, 0.25F, actual, 1);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "s_syr2k invalid ldc rejected");
    assert_float_matrix_close(actual, original, 2, 2, 2, 1e-6F, "s_syr2k unchanged");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

int main(void) {
    printf("=== fb_sparse_s_syr2k basic tests ===\n");
    test_fb_sparse_s_syr2k_values();
    test_fb_sparse_s_syr2k_invalid_ldc_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
