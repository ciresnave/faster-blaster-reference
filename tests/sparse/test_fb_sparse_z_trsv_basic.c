#include "complex_math_builtins.h"
#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>

#define MAKE_CDOUBLE(r, i) (__builtin_complex((double)(r), (double)(i)))

static fb_sparse_mat_t *make_sparse_z_lower_trsv_basic(void) {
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

static void assert_cdouble_eq(double _Complex actual, double _Complex expected, double tol, const char *label) {
    char real_label[128];
    char imag_label[128];

    snprintf(real_label, sizeof(real_label), "%s.real", label);
    snprintf(imag_label, sizeof(imag_label), "%s.imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void test_fb_sparse_z_trsv_conj_transpose_values(void) {
    double _Complex y[2] = {
        MAKE_CDOUBLE(7.0, 4.0),
        MAKE_CDOUBLE(7.0, -1.0),
    };
    double _Complex actual[2] = {
        MAKE_CDOUBLE(0.0, 0.0),
        MAKE_CDOUBLE(0.0, 0.0),
    };
    fb_sparse_mat_t *mat = make_sparse_z_lower_trsv_basic();

    ASSERT_TRUE(mat != NULL, "make_sparse_z_lower_trsv_basic non-null");

    fb_status_t status = fb_sparse_z_trsv(mat, FB_SPARSE_CONJUGATE_TRANSPOSE, FB_SPARSE_FILL_LOWER,
                                          FB_SPARSE_DIAG_NON_UNIT, MAKE_CDOUBLE(1.0, 0.0), y, actual);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "z_trsv values status");
    assert_cdouble_eq(actual[0], MAKE_CDOUBLE(1.0, 1.0), 1e-12, "z_trsv x[0]");
    assert_cdouble_eq(actual[1], MAKE_CDOUBLE(2.0, -1.0), 1e-12, "z_trsv x[1]");

    fb_sparse_destroy(mat);
}

static void test_fb_sparse_z_trsv_null_y_rejected(void) {
    double _Complex actual[2] = {
        MAKE_CDOUBLE(3.0, -2.0),
        MAKE_CDOUBLE(1.0, 4.0),
    };
    fb_sparse_mat_t *mat = make_sparse_z_lower_trsv_basic();

    ASSERT_TRUE(mat != NULL, "make_sparse_z_lower_trsv_basic for null y non-null");

    fb_status_t status = fb_sparse_z_trsv(mat, FB_SPARSE_CONJUGATE_TRANSPOSE, FB_SPARSE_FILL_LOWER,
                                          FB_SPARSE_DIAG_NON_UNIT, MAKE_CDOUBLE(1.0, 0.0), NULL, actual);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "z_trsv null y rejected");
    assert_cdouble_eq(actual[0], MAKE_CDOUBLE(3.0, -2.0), 1e-12, "z_trsv unchanged[0]");
    assert_cdouble_eq(actual[1], MAKE_CDOUBLE(1.0, 4.0), 1e-12, "z_trsv unchanged[1]");

    fb_sparse_destroy(mat);
}

int main(void) {
    printf("=== fb_sparse_z_trsv basic tests ===\n");
    test_fb_sparse_z_trsv_conj_transpose_values();
    test_fb_sparse_z_trsv_null_y_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}