#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>

#define MAKE_CFLOAT(r, i) (__builtin_complex((float)(r), (float)(i)))
#define MAKE_CDOUBLE(r, i) (__builtin_complex((double)(r), (double)(i)))

static fb_sparse_mat_t *make_sparse_s_diag_symv(void) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    float values[2] = {2.0F, 3.0F};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_s_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_c_diag_symv(void) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    float _Complex values[2] = {MAKE_CFLOAT(1.0F, 0.5F), MAKE_CFLOAT(2.0F, -1.0F)};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_c_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_z_nonsquare_symv(void) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    double _Complex values[2] = {MAKE_CDOUBLE(1.0, 0.0), MAKE_CDOUBLE(2.0, 1.0)};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_z_create_coo(&mat, 2, 3, 2, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_symv_generic_null_alpha(void) {
    fb_sparse_mat_t *a = make_sparse_s_diag_symv();
    float x[2] = {1.0F, 1.0F};
    float beta = 0.5F;
    float y[2] = {4.0F, -3.0F};
    float original[2] = {4.0F, -3.0F};
    ASSERT_TRUE(a != NULL, "make_sparse_s_diag_symv non-null");

    fb_status_t st = fb_sparse_symv(a, FB_SPARSE_FILL_LOWER, NULL, x, &beta, y);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "generic symv null alpha");
    ASSERT_EQ_FLT(y[0], original[0], 1e-6F, "generic symv unchanged[0]");
    ASSERT_EQ_FLT(y[1], original[1], 1e-6F, "generic symv unchanged[1]");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_d_symv_dtype_rejected(void) {
    fb_sparse_mat_t *a = make_sparse_s_diag_symv();
    double x[2] = {1.0, 1.0};
    double y[2] = {3.0, 5.0};
    double original[2] = {3.0, 5.0};
    ASSERT_TRUE(a != NULL, "make_sparse_s_diag_symv for d_symv non-null");

    fb_status_t st = fb_sparse_d_symv(a, FB_SPARSE_FILL_LOWER, 1.0, x, 0.25, y);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "typed d_symv dtype rejected");
    ASSERT_EQ_DBL(y[0], original[0], 1e-12, "typed d_symv unchanged[0]");
    ASSERT_EQ_DBL(y[1], original[1], 1e-12, "typed d_symv unchanged[1]");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_z_symv_nonsquare_rejected(void) {
    fb_sparse_mat_t *a = make_sparse_z_nonsquare_symv();
    double _Complex x[2] = {MAKE_CDOUBLE(1.0, 0.0), MAKE_CDOUBLE(2.0, -1.0)};
    double _Complex y[2] = {MAKE_CDOUBLE(3.0, 1.0), MAKE_CDOUBLE(-4.0, 0.5)};
    double _Complex original[2] = {MAKE_CDOUBLE(3.0, 1.0), MAKE_CDOUBLE(-4.0, 0.5)};
    ASSERT_TRUE(a != NULL, "make_sparse_z_nonsquare_symv non-null");

    fb_status_t st = fb_sparse_z_symv(a, FB_SPARSE_FILL_UPPER, MAKE_CDOUBLE(1.0, 0.0), x, MAKE_CDOUBLE(0.5, 0.0), y);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "typed z_symv nonsquare rejected");
    ASSERT_EQ_DBL(creal(y[0]), creal(original[0]), 1e-12, "typed z_symv unchanged[0].real");
    ASSERT_EQ_DBL(cimag(y[0]), cimag(original[0]), 1e-12, "typed z_symv unchanged[0].imag");
    ASSERT_EQ_DBL(creal(y[1]), creal(original[1]), 1e-12, "typed z_symv unchanged[1].real");
    ASSERT_EQ_DBL(cimag(y[1]), cimag(original[1]), 1e-12, "typed z_symv unchanged[1].imag");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_hermv_generic_null_beta(void) {
    fb_sparse_mat_t *a = make_sparse_c_diag_symv();
    float _Complex alpha = MAKE_CFLOAT(1.0F, 0.0F);
    float _Complex x[2] = {MAKE_CFLOAT(1.0F, 1.0F), MAKE_CFLOAT(-2.0F, 0.5F)};
    float _Complex y[2] = {MAKE_CFLOAT(2.0F, -1.0F), MAKE_CFLOAT(3.0F, 0.25F)};
    float _Complex original[2] = {MAKE_CFLOAT(2.0F, -1.0F), MAKE_CFLOAT(3.0F, 0.25F)};
    ASSERT_TRUE(a != NULL, "make_sparse_c_diag_symv for hermv non-null");

    fb_status_t st = fb_sparse_hermv(a, FB_SPARSE_FILL_LOWER, &alpha, x, NULL, y);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "generic hermv null beta");
    ASSERT_EQ_FLT(crealf(y[0]), crealf(original[0]), 1e-6F, "generic hermv unchanged[0].real");
    ASSERT_EQ_FLT(cimagf(y[0]), cimagf(original[0]), 1e-6F, "generic hermv unchanged[0].imag");
    ASSERT_EQ_FLT(crealf(y[1]), crealf(original[1]), 1e-6F, "generic hermv unchanged[1].real");
    ASSERT_EQ_FLT(cimagf(y[1]), cimagf(original[1]), 1e-6F, "generic hermv unchanged[1].imag");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_z_hermv_dtype_rejected(void) {
    fb_sparse_mat_t *a = make_sparse_c_diag_symv();
    double _Complex x[2] = {MAKE_CDOUBLE(1.0, 0.0), MAKE_CDOUBLE(0.5, -1.0)};
    double _Complex y[2] = {MAKE_CDOUBLE(-1.0, 2.0), MAKE_CDOUBLE(4.0, -0.5)};
    double _Complex original[2] = {MAKE_CDOUBLE(-1.0, 2.0), MAKE_CDOUBLE(4.0, -0.5)};
    ASSERT_TRUE(a != NULL, "make_sparse_c_diag_symv for z_hermv non-null");

    fb_status_t st = fb_sparse_z_hermv(a, FB_SPARSE_FILL_UPPER, MAKE_CDOUBLE(1.0, 0.0), x, MAKE_CDOUBLE(0.25, 0.0), y);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "typed z_hermv dtype rejected");
    ASSERT_EQ_DBL(creal(y[0]), creal(original[0]), 1e-12, "typed z_hermv unchanged[0].real");
    ASSERT_EQ_DBL(cimag(y[0]), cimag(original[0]), 1e-12, "typed z_hermv unchanged[0].imag");
    ASSERT_EQ_DBL(creal(y[1]), creal(original[1]), 1e-12, "typed z_hermv unchanged[1].real");
    ASSERT_EQ_DBL(cimag(y[1]), cimag(original[1]), 1e-12, "typed z_hermv unchanged[1].imag");

    fb_sparse_destroy(a);
}

int main(void) {
    printf("=== sparse symv/hermv validation tests ===\n");
    test_fb_sparse_symv_generic_null_alpha();
    test_fb_sparse_d_symv_dtype_rejected();
    test_fb_sparse_z_symv_nonsquare_rejected();
    test_fb_sparse_hermv_generic_null_beta();
    test_fb_sparse_z_hermv_dtype_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}