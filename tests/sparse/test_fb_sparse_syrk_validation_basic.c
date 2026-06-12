#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>

#define MAKE_CFLOAT(r, i) (__builtin_complex((float)(r), (float)(i)))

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

static void assert_cfloat_matrix_close(const float _Complex *actual, const float _Complex *expected, int rows, int cols,
                                       int ld, float tol, const char *name) {
    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            char label_real[128];
            char label_imag[128];
            snprintf(label_real, sizeof(label_real), "%s[%d,%d].real", name, row, col);
            snprintf(label_imag, sizeof(label_imag), "%s[%d,%d].imag", name, row, col);
            ASSERT_EQ_FLT(crealf(actual[row + (col * ld)]), crealf(expected[row + (col * ld)]), tol, label_real);
            ASSERT_EQ_FLT(cimagf(actual[row + (col * ld)]), cimagf(expected[row + (col * ld)]), tol, label_imag);
        }
    }
}

static fb_sparse_mat_t *make_sparse_s_diag(void) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    float values[2] = {2.0F, 3.0F};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_s_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_c_diag(void) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    float _Complex values[2] = {
        MAKE_CFLOAT(1.0F, 0.5F),
        MAKE_CFLOAT(2.0F, -1.0F),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_c_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_syrk_generic_null_alpha(void) {
    fb_sparse_mat_t *a = make_sparse_s_diag();
    float beta = 0.5F;
    float actual[4] = {1.0F, 2.0F, 2.0F, 4.0F};
    float original[4] = {1.0F, 2.0F, 2.0F, 4.0F};
    ASSERT_TRUE(a != NULL, "make_sparse_s_diag for generic syrk non-null");

    fb_status_t st = fb_sparse_syrk(a, FB_SPARSE_FILL_LOWER, FB_SPARSE_NON_TRANSPOSE, NULL, &beta, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "generic syrk null alpha");
    ASSERT_EQ_FLT(actual[0], original[0], 1e-6F, "generic syrk unchanged[0]");
    ASSERT_EQ_FLT(actual[1], original[1], 1e-6F, "generic syrk unchanged[1]");
    ASSERT_EQ_FLT(actual[2], original[2], 1e-6F, "generic syrk unchanged[2]");
    ASSERT_EQ_FLT(actual[3], original[3], 1e-6F, "generic syrk unchanged[3]");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_d_syrk_dtype_rejected(void) {
    fb_sparse_mat_t *a = make_sparse_s_diag();
    double actual[4] = {3.0, 1.0, 1.0, 5.0};
    double original[4] = {3.0, 1.0, 1.0, 5.0};
    ASSERT_TRUE(a != NULL, "make_sparse_s_diag for typed d_syrk non-null");

    fb_status_t st = fb_sparse_d_syrk(a, FB_SPARSE_FILL_UPPER, FB_SPARSE_NON_TRANSPOSE, 1.0, 0.25, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "typed d_syrk dtype rejected");
    assert_double_matrix_close(actual, original, 2, 2, 2, 1e-12, "typed d_syrk unchanged");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_c_syrk_invalid_ldc(void) {
    fb_sparse_mat_t *a = make_sparse_c_diag();
    float _Complex actual[4] = {
        MAKE_CFLOAT(3.0F, 0.0F),
        MAKE_CFLOAT(1.0F, -2.0F),
        MAKE_CFLOAT(1.0F, 2.0F),
        MAKE_CFLOAT(5.0F, 0.0F),
    };
    float _Complex original[4] = {
        MAKE_CFLOAT(3.0F, 0.0F),
        MAKE_CFLOAT(1.0F, -2.0F),
        MAKE_CFLOAT(1.0F, 2.0F),
        MAKE_CFLOAT(5.0F, 0.0F),
    };
    ASSERT_TRUE(a != NULL, "make_sparse_c_diag for invalid ldc non-null");

    fb_status_t st = fb_sparse_c_syrk(a, FB_SPARSE_FILL_LOWER, FB_SPARSE_NON_TRANSPOSE, MAKE_CFLOAT(1.0F, 0.0F),
                                      MAKE_CFLOAT(0.5F, 0.0F), actual, 1);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "c_syrk invalid ldc");
    assert_cfloat_matrix_close(actual, original, 2, 2, 2, 1e-6F, "c_syrk unchanged on invalid ldc");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_z_syrk_dtype_rejected(void) {
    fb_sparse_mat_t *a = make_sparse_c_diag();
    double _Complex actual[4] = {
        __builtin_complex(2.0, 0.0),
        __builtin_complex(-1.0, 0.5),
        __builtin_complex(-1.0, -0.5),
        __builtin_complex(4.0, 0.0),
    };
    double _Complex original[4] = {
        __builtin_complex(2.0, 0.0),
        __builtin_complex(-1.0, 0.5),
        __builtin_complex(-1.0, -0.5),
        __builtin_complex(4.0, 0.0),
    };
    ASSERT_TRUE(a != NULL, "make_sparse_c_diag for typed z_syrk non-null");

    fb_status_t st = fb_sparse_z_syrk(a, FB_SPARSE_FILL_UPPER, FB_SPARSE_NON_TRANSPOSE, __builtin_complex(1.0, 0.0),
                                      __builtin_complex(0.25, 0.0), actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "typed z_syrk dtype rejected");
    ASSERT_EQ_DBL(creal(actual[0]), creal(original[0]), 1e-12, "typed z_syrk unchanged[0].real");
    ASSERT_EQ_DBL(cimag(actual[0]), cimag(original[0]), 1e-12, "typed z_syrk unchanged[0].imag");
    ASSERT_EQ_DBL(creal(actual[1]), creal(original[1]), 1e-12, "typed z_syrk unchanged[1].real");
    ASSERT_EQ_DBL(cimag(actual[1]), cimag(original[1]), 1e-12, "typed z_syrk unchanged[1].imag");
    ASSERT_EQ_DBL(creal(actual[2]), creal(original[2]), 1e-12, "typed z_syrk unchanged[2].real");
    ASSERT_EQ_DBL(cimag(actual[2]), cimag(original[2]), 1e-12, "typed z_syrk unchanged[2].imag");
    ASSERT_EQ_DBL(creal(actual[3]), creal(original[3]), 1e-12, "typed z_syrk unchanged[3].real");
    ASSERT_EQ_DBL(cimag(actual[3]), cimag(original[3]), 1e-12, "typed z_syrk unchanged[3].imag");

    fb_sparse_destroy(a);
}

int main(void) {
    printf("=== sparse syrk validation tests ===\n");
    test_fb_sparse_syrk_generic_null_alpha();
    test_fb_sparse_d_syrk_dtype_rejected();
    test_fb_sparse_c_syrk_invalid_ldc();
    test_fb_sparse_z_syrk_dtype_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}