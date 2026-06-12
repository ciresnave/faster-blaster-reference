#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>

#define MAKE_CFLOAT(r, i) (__builtin_complex((float)(r), (float)(i)))
#define MAKE_CDOUBLE(r, i) (__builtin_complex((double)(r), (double)(i)))

static fb_sparse_mat_t *make_sparse_s_diag_zero(void) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    float values[2] = {2.0F, 0.0F};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_s_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_s_diag_unit(void) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    float values[2] = {1.0F, 1.0F};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_s_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_c_diag(void) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    float _Complex values[2] = {MAKE_CFLOAT(1.0F, 0.0F), MAKE_CFLOAT(2.0F, -1.0F)};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_c_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_precond_apply_generic_null_x(void) {
    fb_sparse_mat_t *a = make_sparse_s_diag_unit();
    float y[2] = {7.0F, -3.0F};
    float original[2] = {7.0F, -3.0F};
    ASSERT_TRUE(a != NULL, "make_sparse_s_diag_unit non-null");

    fb_status_t st = fb_sparse_precond_apply(a, NULL, y);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "generic precond_apply null x");
    ASSERT_EQ_FLT(y[0], original[0], 1e-6F, "generic precond_apply unchanged[0]");
    ASSERT_EQ_FLT(y[1], original[1], 1e-6F, "generic precond_apply unchanged[1]");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_precond_apply_s_zero_diag_identity(void) {
    fb_sparse_mat_t *a = make_sparse_s_diag_zero();
    float x[2] = {4.0F, 5.0F};
    float y[2] = {0.0F, 0.0F};
    ASSERT_TRUE(a != NULL, "make_sparse_s_diag_zero non-null");

    fb_status_t st = fb_sparse_precond_apply_s(a, x, y);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_precond_apply zero diag status");
    ASSERT_EQ_FLT(y[0], 2.0F, 1e-6F, "s_precond_apply zero diag scaled");
    ASSERT_EQ_FLT(y[1], 5.0F, 1e-6F, "s_precond_apply zero diag identity fallback");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_precond_apply_d_dtype_rejected(void) {
    fb_sparse_mat_t *a = make_sparse_s_diag_unit();
    double x[2] = {3.0, 6.0};
    double y[2] = {-1.0, 2.5};
    double original[2] = {-1.0, 2.5};
    ASSERT_TRUE(a != NULL, "make_sparse_s_diag_unit for d_precond_apply non-null");

    fb_status_t st = fb_sparse_precond_apply_d(a, x, y);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "d_precond_apply dtype rejected");
    ASSERT_EQ_DBL(y[0], original[0], 1e-12, "d_precond_apply unchanged[0]");
    ASSERT_EQ_DBL(y[1], original[1], 1e-12, "d_precond_apply unchanged[1]");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_precond_apply_generic_complex_identity(void) {
    fb_sparse_mat_t *a = make_sparse_c_diag();
    float _Complex x[2] = {MAKE_CFLOAT(1.0F, 2.0F), MAKE_CFLOAT(-3.0F, 0.5F)};
    float _Complex y[2] = {MAKE_CFLOAT(0.0F, 0.0F), MAKE_CFLOAT(0.0F, 0.0F)};
    ASSERT_TRUE(a != NULL, "make_sparse_c_diag non-null");

    fb_status_t st = fb_sparse_precond_apply(a, x, y);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "generic complex precond_apply status");
    ASSERT_EQ_FLT(crealf(y[0]), crealf(x[0]), 1e-6F, "generic complex precond_apply copy[0].real");
    ASSERT_EQ_FLT(cimagf(y[0]), cimagf(x[0]), 1e-6F, "generic complex precond_apply copy[0].imag");
    ASSERT_EQ_FLT(crealf(y[1]), crealf(x[1]), 1e-6F, "generic complex precond_apply copy[1].real");
    ASSERT_EQ_FLT(cimagf(y[1]), cimagf(x[1]), 1e-6F, "generic complex precond_apply copy[1].imag");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_precond_apply_z_dtype_rejected(void) {
    fb_sparse_mat_t *a = make_sparse_c_diag();
    double _Complex x[2] = {MAKE_CDOUBLE(1.0, 0.0), MAKE_CDOUBLE(-2.0, 1.0)};
    double _Complex y[2] = {MAKE_CDOUBLE(5.0, -1.0), MAKE_CDOUBLE(6.0, 0.5)};
    double _Complex original[2] = {MAKE_CDOUBLE(5.0, -1.0), MAKE_CDOUBLE(6.0, 0.5)};
    ASSERT_TRUE(a != NULL, "make_sparse_c_diag for z_precond_apply non-null");

    fb_status_t st = fb_sparse_precond_apply_z(a, x, y);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "z_precond_apply dtype rejected");
    ASSERT_EQ_DBL(creal(y[0]), creal(original[0]), 1e-12, "z_precond_apply unchanged[0].real");
    ASSERT_EQ_DBL(cimag(y[0]), cimag(original[0]), 1e-12, "z_precond_apply unchanged[0].imag");
    ASSERT_EQ_DBL(creal(y[1]), creal(original[1]), 1e-12, "z_precond_apply unchanged[1].real");
    ASSERT_EQ_DBL(cimag(y[1]), cimag(original[1]), 1e-12, "z_precond_apply unchanged[1].imag");

    fb_sparse_destroy(a);
}

int main(void) {
    printf("=== sparse precond_apply validation tests ===\n");
    test_fb_sparse_precond_apply_generic_null_x();
    test_fb_sparse_precond_apply_s_zero_diag_identity();
    test_fb_sparse_precond_apply_d_dtype_rejected();
    test_fb_sparse_precond_apply_generic_complex_identity();
    test_fb_sparse_precond_apply_z_dtype_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}