#include "complex_math_builtins.h"
#include "fb_sparse.h"
#include "test_common.h"

#define MAKE_CDOUBLE(r, i) (__builtin_complex((double)(r), (double)(i)))

static fb_sparse_mat_t *make_sparse_z_diag(void) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    double _Complex values[2] = {MAKE_CDOUBLE(1.0, 0.0), MAKE_CDOUBLE(2.0, -1.0)};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_z_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return status == FB_STATUS_SUCCESS ? mat : NULL;
}

static void test_fb_sparse_precond_apply_z_copies_complex_input(void) {
    TEST_CASE("fb_sparse_precond_apply_z copies complex input");

    fb_sparse_mat_t *mat = make_sparse_z_diag();
    double _Complex x[2] = {MAKE_CDOUBLE(1.0, 2.0), MAKE_CDOUBLE(-3.0, 0.5)};
    double _Complex y[2] = {MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(0.0, 0.0)};

    ASSERT_TRUE(mat != NULL, "fb_sparse_precond_apply_z matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_precond_apply_z(mat, x, y), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_precond_apply_z status");
    ASSERT_EQ_DBL(creal(y[0]), creal(x[0]), 1e-12, "fb_sparse_precond_apply_z y[0].real");
    ASSERT_EQ_DBL(cimag(y[0]), cimag(x[0]), 1e-12, "fb_sparse_precond_apply_z y[0].imag");
    ASSERT_EQ_DBL(creal(y[1]), creal(x[1]), 1e-12, "fb_sparse_precond_apply_z y[1].real");
    ASSERT_EQ_DBL(cimag(y[1]), cimag(x[1]), 1e-12, "fb_sparse_precond_apply_z y[1].imag");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_precond_apply_z_rejects_null_output(void) {
    TEST_CASE("fb_sparse_precond_apply_z rejects NULL output");

    fb_sparse_mat_t *mat = make_sparse_z_diag();
    double _Complex x[2] = {MAKE_CDOUBLE(1.0, 0.0), MAKE_CDOUBLE(-2.0, 1.0)};

    ASSERT_TRUE(mat != NULL, "fb_sparse_precond_apply_z invalid matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_precond_apply_z(mat, x, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_precond_apply_z NULL output");
    fb_sparse_destroy(mat);
}

int main(void) {
    TEST_SUITE("fb_sparse_precond_apply_z_basic");
    test_fb_sparse_precond_apply_z_copies_complex_input();
    test_fb_sparse_precond_apply_z_rejects_null_output();
    print_test_summary("fb_sparse_precond_apply_z_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
