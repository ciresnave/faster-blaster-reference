#include "complex_math_builtins.h"
#include "fb_sparse.h"
#include "test_common.h"

#define MAKE_CFLOAT(r, i) (__builtin_complex((float)(r), (float)(i)))

static fb_sparse_mat_t *make_sparse_c_diag(void) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    float _Complex values[2] = {MAKE_CFLOAT(1.0F, 0.0F), MAKE_CFLOAT(2.0F, -1.0F)};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_c_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return status == FB_STATUS_SUCCESS ? mat : NULL;
}

static void test_fb_sparse_precond_apply_c_copies_complex_input(void) {
    TEST_CASE("fb_sparse_precond_apply_c copies complex input");

    fb_sparse_mat_t *mat = make_sparse_c_diag();
    float _Complex x[2] = {MAKE_CFLOAT(1.0F, 2.0F), MAKE_CFLOAT(-3.0F, 0.5F)};
    float _Complex y[2] = {MAKE_CFLOAT(0.0F, 0.0F), MAKE_CFLOAT(0.0F, 0.0F)};

    ASSERT_TRUE(mat != NULL, "fb_sparse_precond_apply_c matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_precond_apply_c(mat, x, y), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_precond_apply_c status");
    ASSERT_EQ_FLT(crealf(y[0]), crealf(x[0]), 1e-6F, "fb_sparse_precond_apply_c y[0].real");
    ASSERT_EQ_FLT(cimagf(y[0]), cimagf(x[0]), 1e-6F, "fb_sparse_precond_apply_c y[0].imag");
    ASSERT_EQ_FLT(crealf(y[1]), crealf(x[1]), 1e-6F, "fb_sparse_precond_apply_c y[1].real");
    ASSERT_EQ_FLT(cimagf(y[1]), cimagf(x[1]), 1e-6F, "fb_sparse_precond_apply_c y[1].imag");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_precond_apply_c_rejects_null_input(void) {
    TEST_CASE("fb_sparse_precond_apply_c rejects NULL input");

    fb_sparse_mat_t *mat = make_sparse_c_diag();
    float _Complex y[2] = {MAKE_CFLOAT(5.0F, -1.0F), MAKE_CFLOAT(6.0F, 0.5F)};
    float _Complex original[2] = {MAKE_CFLOAT(5.0F, -1.0F), MAKE_CFLOAT(6.0F, 0.5F)};

    ASSERT_TRUE(mat != NULL, "fb_sparse_precond_apply_c invalid matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_precond_apply_c(mat, NULL, y), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_precond_apply_c NULL input");
    ASSERT_EQ_FLT(crealf(y[0]), crealf(original[0]), 1e-6F, "fb_sparse_precond_apply_c unchanged[0].real");
    ASSERT_EQ_FLT(cimagf(y[0]), cimagf(original[0]), 1e-6F, "fb_sparse_precond_apply_c unchanged[0].imag");
    ASSERT_EQ_FLT(crealf(y[1]), crealf(original[1]), 1e-6F, "fb_sparse_precond_apply_c unchanged[1].real");
    ASSERT_EQ_FLT(cimagf(y[1]), cimagf(original[1]), 1e-6F, "fb_sparse_precond_apply_c unchanged[1].imag");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_precond_apply_c_basic");
    test_fb_sparse_precond_apply_c_copies_complex_input();
    test_fb_sparse_precond_apply_c_rejects_null_input();
    print_test_summary("fb_sparse_precond_apply_c_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
