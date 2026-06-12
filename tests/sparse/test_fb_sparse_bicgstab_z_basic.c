#include "fb_sparse.h"
#include "test_common.h"

#include <stdlib.h>
#include <string.h>

static fb_sparse_mat_t *make_diag_z(double _Complex diag_value) {
    int *row_ptr = (int *)malloc(4 * sizeof(int));
    int *col_ind = (int *)malloc(3 * sizeof(int));
    double _Complex *values = (double _Complex *)malloc(3 * sizeof(double _Complex));
    if (!row_ptr || !col_ind || !values) {
        free(row_ptr);
        free(col_ind);
        free(values);
        return NULL;
    }

    int rp[4] = {0, 1, 2, 3};
    int ci[3] = {0, 1, 2};
    double _Complex vs[3] = {diag_value, diag_value, diag_value};
    memcpy(row_ptr, rp, sizeof(rp));
    memcpy(col_ind, ci, sizeof(ci));
    memcpy(values, vs, sizeof(vs));

    fb_sparse_mat_t *mat = NULL;
    fb_sparse_z_create_csr(&mat, 3, 3, 3, row_ptr, col_ind, values);
    return mat;
}

static void test_fb_sparse_bicgstab_z_solves_complex_system(void) {
    TEST_CASE("fb_sparse_bicgstab_z solves a trivial complex system");

    fb_sparse_mat_t *mat = make_diag_z(4.0);
    double _Complex x[3] = {0.0, 0.0, 0.0};
    const double _Complex b[3] = {4.0, 4.0, 4.0};
    int iters = 0;
    double resid = 0.0;

    ASSERT_TRUE(mat != NULL, "fb_sparse_bicgstab_z matrix created");
    if (!mat) {
        return;
    }

    ASSERT_EQ_INT((int)fb_sparse_bicgstab_z(mat, 3, x, b, 100, 1e-10, &iters, &resid), (int)FB_STATUS_SUCCESS,
                  "fb_sparse_bicgstab_z status");
    ASSERT_EQ_DBL(creal(x[0]), 1.0, 1e-8, "fb_sparse_bicgstab_z real x[0]");
    ASSERT_EQ_DBL(creal(x[1]), 1.0, 1e-8, "fb_sparse_bicgstab_z real x[1]");
    ASSERT_EQ_DBL(creal(x[2]), 1.0, 1e-8, "fb_sparse_bicgstab_z real x[2]");
    ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1e-8, "fb_sparse_bicgstab_z imag x[0]");
    ASSERT_EQ_DBL(cimag(x[1]), 0.0, 1e-8, "fb_sparse_bicgstab_z imag x[1]");
    ASSERT_EQ_DBL(cimag(x[2]), 0.0, 1e-8, "fb_sparse_bicgstab_z imag x[2]");
    fb_sparse_destroy(mat);
}

static void test_fb_sparse_bicgstab_z_rejects_null_matrix(void) {
    TEST_CASE("fb_sparse_bicgstab_z rejects NULL matrix");

    double _Complex x[1] = {0.0};
    const double _Complex b[1] = {1.0};
    ASSERT_EQ_INT((int)fb_sparse_bicgstab_z(NULL, 1, x, b, 10, 1e-6, NULL, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_sparse_bicgstab_z NULL matrix");
}

int main(void) {
    TEST_SUITE("fb_sparse_bicgstab_z_basic");
    test_fb_sparse_bicgstab_z_solves_complex_system();
    test_fb_sparse_bicgstab_z_rejects_null_matrix();
    print_test_summary("fb_sparse_bicgstab_z_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
