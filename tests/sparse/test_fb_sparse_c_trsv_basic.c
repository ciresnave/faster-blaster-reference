#include "complex_math_builtins.h"
#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>

#define MAKE_CFLOAT(r, i) (__builtin_complex((float)(r), (float)(i)))

static fb_sparse_mat_t *make_sparse_c_lower_trsv_basic(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    float _Complex values[3] = {
        MAKE_CFLOAT(2.0f, 1.0f),
        MAKE_CFLOAT(1.0f, -2.0f),
        MAKE_CFLOAT(3.0f, -1.0f),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_c_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void assert_cfloat_eq(float _Complex actual, float _Complex expected, float tol, const char *label) {
    char real_label[128];
    char imag_label[128];

    snprintf(real_label, sizeof(real_label), "%s.real", label);
    snprintf(imag_label, sizeof(imag_label), "%s.imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void test_fb_sparse_c_trsv_conj_transpose_values(void) {
    float _Complex y[2] = {
        MAKE_CFLOAT(7.0f, 4.0f),
        MAKE_CFLOAT(7.0f, -1.0f),
    };
    float _Complex actual[2] = {
        MAKE_CFLOAT(0.0f, 0.0f),
        MAKE_CFLOAT(0.0f, 0.0f),
    };
    fb_sparse_mat_t *mat = make_sparse_c_lower_trsv_basic();

    ASSERT_TRUE(mat != NULL, "make_sparse_c_lower_trsv_basic non-null");

    fb_status_t status = fb_sparse_c_trsv(mat, FB_SPARSE_CONJUGATE_TRANSPOSE, FB_SPARSE_FILL_LOWER,
                                          FB_SPARSE_DIAG_NON_UNIT, MAKE_CFLOAT(1.0f, 0.0f), y, actual);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "c_trsv values status");
    assert_cfloat_eq(actual[0], MAKE_CFLOAT(1.0f, 1.0f), 1e-5f, "c_trsv x[0]");
    assert_cfloat_eq(actual[1], MAKE_CFLOAT(2.0f, -1.0f), 1e-5f, "c_trsv x[1]");

    fb_sparse_destroy(mat);
}

static void test_fb_sparse_c_trsv_null_y_rejected(void) {
    float _Complex actual[2] = {
        MAKE_CFLOAT(3.0f, -2.0f),
        MAKE_CFLOAT(1.0f, 4.0f),
    };
    fb_sparse_mat_t *mat = make_sparse_c_lower_trsv_basic();

    ASSERT_TRUE(mat != NULL, "make_sparse_c_lower_trsv_basic for null y non-null");

    fb_status_t status = fb_sparse_c_trsv(mat, FB_SPARSE_CONJUGATE_TRANSPOSE, FB_SPARSE_FILL_LOWER,
                                          FB_SPARSE_DIAG_NON_UNIT, MAKE_CFLOAT(1.0f, 0.0f), NULL, actual);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "c_trsv null y rejected");
    assert_cfloat_eq(actual[0], MAKE_CFLOAT(3.0f, -2.0f), 1e-5f, "c_trsv unchanged[0]");
    assert_cfloat_eq(actual[1], MAKE_CFLOAT(1.0f, 4.0f), 1e-5f, "c_trsv unchanged[1]");

    fb_sparse_destroy(mat);
}

int main(void) {
    printf("=== fb_sparse_c_trsv basic tests ===\n");
    test_fb_sparse_c_trsv_conj_transpose_values();
    test_fb_sparse_c_trsv_null_y_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}