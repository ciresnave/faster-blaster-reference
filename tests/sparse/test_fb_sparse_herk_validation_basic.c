#include "complex_math_builtins.h"
#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>
#include <string.h>

#define MAKE_CFLOAT(r, i) (__builtin_complex((float)(r), (float)(i)))
#define MAKE_CDOUBLE(r, i) (__builtin_complex((double)(r), (double)(i)))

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

static void assert_cdouble_matrix_close(const double _Complex *actual, const double _Complex *expected, int rows,
                                        int cols, int ld, double tol, const char *name) {
    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            char label_real[128];
            char label_imag[128];
            snprintf(label_real, sizeof(label_real), "%s[%d,%d].real", name, row, col);
            snprintf(label_imag, sizeof(label_imag), "%s[%d,%d].imag", name, row, col);
            ASSERT_EQ_DBL(creal(actual[row + (col * ld)]), creal(expected[row + (col * ld)]), tol, label_real);
            ASSERT_EQ_DBL(cimag(actual[row + (col * ld)]), cimag(expected[row + (col * ld)]), tol, label_imag);
        }
    }
}

static fb_sparse_mat_t *make_sparse_z_a(void) {
    int row_ind[3] = {0, 0, 1};
    int col_ind[3] = {0, 1, 1};
    double _Complex values[3] = {
        MAKE_CDOUBLE(1.0, 0.5),
        MAKE_CDOUBLE(-2.0, 1.0),
        MAKE_CDOUBLE(3.0, -1.0),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_z_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_z_b(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    double _Complex values[3] = {
        MAKE_CDOUBLE(0.5, -1.0),
        MAKE_CDOUBLE(2.0, 0.25),
        MAKE_CDOUBLE(-1.5, 0.75),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_z_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_real_diag_s(float diag0, float diag1) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    float values[2] = {diag0, diag1};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_s_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_herk_generic_null_alpha(void) {
    fb_sparse_mat_t *a = make_sparse_z_a();
    double beta = 0.5;
    double _Complex actual[4] = {
        MAKE_CDOUBLE(1.0, 0.0),
        MAKE_CDOUBLE(2.0, -1.0),
        MAKE_CDOUBLE(2.0, 1.0),
        MAKE_CDOUBLE(3.0, 0.0),
    };
    double _Complex original[4] = {
        MAKE_CDOUBLE(1.0, 0.0),
        MAKE_CDOUBLE(2.0, -1.0),
        MAKE_CDOUBLE(2.0, 1.0),
        MAKE_CDOUBLE(3.0, 0.0),
    };
    ASSERT_TRUE(a != NULL, "make_sparse_z_a for generic herk null alpha non-null");

    fb_status_t st = fb_sparse_herk(a, FB_SPARSE_FILL_LOWER, FB_SPARSE_NON_TRANSPOSE, NULL, &beta, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "generic herk null alpha");
    assert_cdouble_matrix_close(actual, original, 2, 2, 2, 1e-12, "generic herk unchanged");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_c_herk_dtype_rejected(void) {
    fb_sparse_mat_t *real_mat = make_real_diag_s(2.0F, 3.0F);
    float _Complex actual[4] = {
        MAKE_CFLOAT(1.0F, 0.5F),
        MAKE_CFLOAT(-2.0F, 1.0F),
        MAKE_CFLOAT(-2.0F, -1.0F),
        MAKE_CFLOAT(4.0F, -0.5F),
    };
    float _Complex original[4] = {
        MAKE_CFLOAT(1.0F, 0.5F),
        MAKE_CFLOAT(-2.0F, 1.0F),
        MAKE_CFLOAT(-2.0F, -1.0F),
        MAKE_CFLOAT(4.0F, -0.5F),
    };
    ASSERT_TRUE(real_mat != NULL, "make_real_diag_s for typed herk dtype non-null");

    fb_status_t st = fb_sparse_c_herk(real_mat, FB_SPARSE_FILL_UPPER, FB_SPARSE_NON_TRANSPOSE, 1.0F, 0.25F, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "typed c_herk dtype rejected");
    assert_cfloat_matrix_close(actual, original, 2, 2, 2, 1e-6F, "typed c_herk unchanged");

    fb_sparse_destroy(real_mat);
}

static void test_fb_sparse_z_herk_invalid_ldc(void) {
    fb_sparse_mat_t *a = make_sparse_z_a();
    double _Complex actual[4] = {
        MAKE_CDOUBLE(5.0, 0.0),
        MAKE_CDOUBLE(-1.0, 1.0),
        MAKE_CDOUBLE(-1.0, -1.0),
        MAKE_CDOUBLE(6.0, 0.0),
    };
    double _Complex original[4] = {
        MAKE_CDOUBLE(5.0, 0.0),
        MAKE_CDOUBLE(-1.0, 1.0),
        MAKE_CDOUBLE(-1.0, -1.0),
        MAKE_CDOUBLE(6.0, 0.0),
    };
    ASSERT_TRUE(a != NULL, "make_sparse_z_a for invalid ldc non-null");

    fb_status_t st = fb_sparse_z_herk(a, FB_SPARSE_FILL_LOWER, FB_SPARSE_NON_TRANSPOSE, 1.0, 0.5, actual, 1);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "z_herk invalid ldc");
    assert_cdouble_matrix_close(actual, original, 2, 2, 2, 1e-12, "z_herk unchanged on invalid ldc");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_her2k_generic_null_alpha(void) {
    fb_sparse_mat_t *a = make_sparse_z_a();
    fb_sparse_mat_t *b = make_sparse_z_b();
    double beta = 0.125;
    double _Complex actual[4] = {
        MAKE_CDOUBLE(1.0, 0.0),
        MAKE_CDOUBLE(0.25, -0.5),
        MAKE_CDOUBLE(0.25, 0.5),
        MAKE_CDOUBLE(2.0, 0.0),
    };
    double _Complex original[4] = {
        MAKE_CDOUBLE(1.0, 0.0),
        MAKE_CDOUBLE(0.25, -0.5),
        MAKE_CDOUBLE(0.25, 0.5),
        MAKE_CDOUBLE(2.0, 0.0),
    };
    ASSERT_TRUE(a != NULL, "make_sparse_z_a for generic her2k null alpha non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_z_b for generic her2k null alpha non-null");

    fb_status_t st = fb_sparse_her2k(a, b, FB_SPARSE_FILL_UPPER, NULL, &beta, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "generic her2k null alpha");
    assert_cdouble_matrix_close(actual, original, 2, 2, 2, 1e-12, "generic her2k unchanged");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

static void test_fb_sparse_c_her2k_dtype_rejected(void) {
    fb_sparse_mat_t *a = make_real_diag_s(1.0F, 2.0F);
    fb_sparse_mat_t *b = make_real_diag_s(3.0F, 4.0F);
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
    ASSERT_TRUE(a != NULL, "make_real_diag_s A for typed her2k dtype non-null");
    ASSERT_TRUE(b != NULL, "make_real_diag_s B for typed her2k dtype non-null");

    fb_status_t st = fb_sparse_c_her2k(a, b, FB_SPARSE_FILL_LOWER, MAKE_CFLOAT(0.5F, -1.0F), 0.25F, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "typed c_her2k dtype rejected");
    assert_cfloat_matrix_close(actual, original, 2, 2, 2, 1e-6F, "typed c_her2k unchanged");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

int main(void) {
    printf("=== sparse herk/her2k validation tests ===\n");
    test_fb_sparse_herk_generic_null_alpha();
    test_fb_sparse_c_herk_dtype_rejected();
    test_fb_sparse_z_herk_invalid_ldc();
    test_fb_sparse_her2k_generic_null_alpha();
    test_fb_sparse_c_her2k_dtype_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}