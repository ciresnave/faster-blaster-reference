#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>

#define MAKE_CDOUBLE(r, i) (__builtin_complex((double)(r), (double)(i)))

static void assert_float_vector_close(const float *actual, const float *expected, int n, float tol, const char *name) {
    for (int i = 0; i < n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d]", name, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, label);
    }
}

static void assert_cdouble_vector_close(const double _Complex *actual, const double _Complex *expected, int n,
                                        double tol, const char *name) {
    for (int i = 0; i < n; ++i) {
        char label_real[128];
        char label_imag[128];
        snprintf(label_real, sizeof(label_real), "%s[%d].real", name, i);
        snprintf(label_imag, sizeof(label_imag), "%s[%d].imag", name, i);
        ASSERT_EQ_DBL(creal(actual[i]), creal(expected[i]), tol, label_real);
        ASSERT_EQ_DBL(cimag(actual[i]), cimag(expected[i]), tol, label_imag);
    }
}

static void ref_s_trsv_lower(const float *a, int n, fb_sparse_diag_type_t diag, float alpha, const float *y, float *x) {
    for (int row = 0; row < n; ++row) {
        float acc = alpha * y[row];
        for (int k = 0; k < row; ++k) {
            acc -= a[row + (k * n)] * x[k];
        }
        if (diag == FB_SPARSE_DIAG_NON_UNIT) {
            acc /= a[row + (row * n)];
        }
        x[row] = acc;
    }
}

static void ref_z_trsv_lower_conj_transpose(const double _Complex *a, int n, fb_sparse_diag_type_t diag,
                                            double _Complex alpha, const double _Complex *y, double _Complex *x) {
    for (int row = n - 1; row >= 0; --row) {
        double _Complex acc = alpha * y[row];
        for (int k = row + 1; k < n; ++k) {
            acc -= conj(a[k + (row * n)]) * x[k];
        }
        if (diag == FB_SPARSE_DIAG_NON_UNIT) {
            acc /= conj(a[row + (row * n)]);
        }
        x[row] = acc;
    }
}

static fb_sparse_mat_t *make_sparse_s_lower_trsv(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    float values[3] = {2.0F, 1.0F, 3.0F};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_s_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_d_nonsquare_trsv(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    double values[3] = {2.0, 1.0, 3.0};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_d_create_coo(&mat, 2, 3, 3, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_z_lower_trsv(void) {
    int row_ind[3] = {0, 1, 1};
    int col_ind[3] = {0, 0, 1};
    double _Complex values[3] = {
        MAKE_CDOUBLE(2.0, 1.0),
        MAKE_CDOUBLE(1.0, -2.0),
        MAKE_CDOUBLE(3.0, -1.0),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_z_create_coo(&mat, 2, 2, 3, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_s_trsv_values(void) {
    const float dense_a[4] = {2.0F, 1.0F, 0.0F, 3.0F};
    float y[2] = {1.0F, 7.0F};
    float expected[2] = {0.0F, 0.0F};
    float actual[2] = {-1.0F, -1.0F};
    float alpha = 2.0F;
    fb_sparse_mat_t *a = make_sparse_s_lower_trsv();
    ASSERT_TRUE(a != NULL, "make_sparse_s_lower_trsv non-null");

    ref_s_trsv_lower(dense_a, 2, FB_SPARSE_DIAG_NON_UNIT, alpha, y, expected);

    fb_status_t st =
        fb_sparse_s_trsv(a, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, alpha, y, actual);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "s_trsv values status");
    assert_float_vector_close(actual, expected, 2, 1e-5F, "s_trsv values");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_d_trsv_nonsquare_rejected(void) {
    fb_sparse_mat_t *a = make_sparse_d_nonsquare_trsv();
    double y[2] = {1.0, 2.0};
    double actual[2] = {4.0, -3.0};
    double original[2] = {4.0, -3.0};
    ASSERT_TRUE(a != NULL, "make_sparse_d_nonsquare_trsv non-null");

    fb_status_t st =
        fb_sparse_d_trsv(a, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, 1.0, y, actual);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "d_trsv nonsquare rejected");
    ASSERT_EQ_DBL(actual[0], original[0], 1e-12, "d_trsv unchanged[0]");
    ASSERT_EQ_DBL(actual[1], original[1], 1e-12, "d_trsv unchanged[1]");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_z_trsv_generic_conj_transpose_values(void) {
    const double _Complex dense_a[4] = {
        MAKE_CDOUBLE(2.0, 1.0),
        MAKE_CDOUBLE(1.0, -2.0),
        MAKE_CDOUBLE(0.0, 0.0),
        MAKE_CDOUBLE(3.0, -1.0),
    };
    double _Complex y[2] = {
        MAKE_CDOUBLE(1.0, 1.0),
        MAKE_CDOUBLE(2.0, -1.0),
    };
    double _Complex expected[2] = {0.0, 0.0};
    double _Complex actual[2] = {0.0, 0.0};
    double _Complex alpha = MAKE_CDOUBLE(1.0, -0.5);
    fb_sparse_mat_t *a = make_sparse_z_lower_trsv();
    ASSERT_TRUE(a != NULL, "make_sparse_z_lower_trsv non-null");

    ref_z_trsv_lower_conj_transpose(dense_a, 2, FB_SPARSE_DIAG_NON_UNIT, alpha, y, expected);

    fb_status_t st = fb_sparse_trsv(a, FB_SPARSE_CONJUGATE_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT,
                                    &alpha, y, actual);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "generic z_trsv conj-transpose status");
    assert_cdouble_vector_close(actual, expected, 2, 1e-12, "generic z_trsv conj-transpose");

    fb_sparse_destroy(a);
}

static void test_fb_sparse_trsv_generic_null_alpha(void) {
    fb_sparse_mat_t *a = make_sparse_s_lower_trsv();
    float y[2] = {1.0F, 7.0F};
    float actual[2] = {5.0F, -4.0F};
    float original[2] = {5.0F, -4.0F};
    ASSERT_TRUE(a != NULL, "make_sparse_s_lower_trsv for generic null alpha non-null");

    fb_status_t st =
        fb_sparse_trsv(a, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER, FB_SPARSE_DIAG_NON_UNIT, NULL, y, actual);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "generic trsv null alpha");
    ASSERT_EQ_FLT(actual[0], original[0], 1e-6F, "generic trsv unchanged[0]");
    ASSERT_EQ_FLT(actual[1], original[1], 1e-6F, "generic trsv unchanged[1]");

    fb_sparse_destroy(a);
}

int main(void) {
    printf("=== sparse trsv tests ===\n");
    test_fb_sparse_s_trsv_values();
    test_fb_sparse_d_trsv_nonsquare_rejected();
    test_fb_sparse_z_trsv_generic_conj_transpose_values();
    test_fb_sparse_trsv_generic_null_alpha();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}