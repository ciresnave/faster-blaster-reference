#include "complex_math_builtins.h"
#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>

#define MAKE_CDOUBLE(r, i) (__builtin_complex((double)(r), (double)(i)))

static fb_sparse_mat_t *make_sparse_z_lower_trsm_basic(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    double _Complex values[3] = {
        MAKE_CDOUBLE(2.0, 1.0),
        MAKE_CDOUBLE(1.0, -2.0),
        MAKE_CDOUBLE(3.0, -1.0),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_z_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void assert_cdouble_matrix_eq(const double _Complex *actual, const double _Complex *expected, int rows, int cols,
                                     int ld, double tol, const char *name) {
    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            char real_label[128];
            char imag_label[128];
            snprintf(real_label, sizeof(real_label), "%s[%d,%d].real", name, row, col);
            snprintf(imag_label, sizeof(imag_label), "%s[%d,%d].imag", name, row, col);
            ASSERT_EQ_DBL(creal(actual[row + (col * ld)]), creal(expected[row + (col * ld)]), tol, real_label);
            ASSERT_EQ_DBL(cimag(actual[row + (col * ld)]), cimag(expected[row + (col * ld)]), tol, imag_label);
        }
    }
}

static void test_fb_sparse_z_trsm_values(void) {
    double _Complex b[4] = {
        MAKE_CDOUBLE(1.0, 3.0),
        MAKE_CDOUBLE(8.0, -6.0),
        MAKE_CDOUBLE(-2.5, 0.0),
        MAKE_CDOUBLE(2.25, 6.75),
    };
    double _Complex actual[4] = {
        MAKE_CDOUBLE(0.0, 0.0),
        MAKE_CDOUBLE(0.0, 0.0),
        MAKE_CDOUBLE(0.0, 0.0),
        MAKE_CDOUBLE(0.0, 0.0),
    };
    double _Complex expected[4] = {
        MAKE_CDOUBLE(1.0, 1.0),
        MAKE_CDOUBLE(2.0, -1.0),
        MAKE_CDOUBLE(-1.0, 0.5),
        MAKE_CDOUBLE(0.25, 1.5),
    };
    fb_sparse_mat_t *mat = make_sparse_z_lower_trsm_basic();

    ASSERT_TRUE(mat != NULL, "make_sparse_z_lower_trsm_basic non-null");

    fb_status_t status = fb_sparse_z_trsm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT,
                                          2, MAKE_CDOUBLE(1.0, 0.0), b, 2, actual, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "z_trsm values status");
    assert_cdouble_matrix_eq(actual, expected, 2, 2, 2, 1e-12, "z_trsm values");

    fb_sparse_destroy(mat);
}

static void test_fb_sparse_z_trsm_null_b_rejected(void) {
    double _Complex actual[4] = {
        MAKE_CDOUBLE(3.0, -2.0),
        MAKE_CDOUBLE(1.0, 4.0),
        MAKE_CDOUBLE(-1.0, 0.5),
        MAKE_CDOUBLE(0.25, 1.5),
    };
    double _Complex original[4] = {
        MAKE_CDOUBLE(3.0, -2.0),
        MAKE_CDOUBLE(1.0, 4.0),
        MAKE_CDOUBLE(-1.0, 0.5),
        MAKE_CDOUBLE(0.25, 1.5),
    };
    fb_sparse_mat_t *mat = make_sparse_z_lower_trsm_basic();

    ASSERT_TRUE(mat != NULL, "make_sparse_z_lower_trsm_basic for null b non-null");

    fb_status_t status = fb_sparse_z_trsm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT,
                                          2, MAKE_CDOUBLE(1.0, 0.0), NULL, 2, actual, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "z_trsm null B rejected");
    assert_cdouble_matrix_eq(actual, original, 2, 2, 2, 1e-12, "z_trsm unchanged");

    fb_sparse_destroy(mat);
}

int main(void) {
    printf("=== fb_sparse_z_trsm basic tests ===\n");
    test_fb_sparse_z_trsm_values();
    test_fb_sparse_z_trsm_null_b_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}