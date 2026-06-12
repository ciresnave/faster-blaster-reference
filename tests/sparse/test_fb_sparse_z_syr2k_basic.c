#include "complex_math_builtins.h"
#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>
#include <string.h>

#define MAKE_CDOUBLE(r, i) (__builtin_complex((double)(r), (double)(i)))

static void assert_cdouble_matrix_close(const double _Complex *actual, const double _Complex *expected, int rows,
                                        int cols, int ld, double tol, const char *name) {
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

static void ref_z_syr2k(const double _Complex *a, const double _Complex *b, int rows, int cols,
                        double _Complex alpha, double _Complex beta, const double _Complex *c_in,
                        double _Complex *c_out, int ldC) {
    for (int col = 0; col < rows; ++col) {
        for (int row = 0; row <= col; ++row) {
            double _Complex dot_ab = 0.0;
            double _Complex dot_ba = 0.0;
            for (int k = 0; k < cols; ++k) {
                dot_ab += a[(row * cols) + k] * b[(col * cols) + k];
                dot_ba += b[(row * cols) + k] * a[(col * cols) + k];
            }
            double _Complex updated = (beta * c_in[row + (col * ldC)]) + (alpha * (dot_ab + dot_ba));
            c_out[row + (col * ldC)] = updated;
            if (row != col) {
                c_out[col + (row * ldC)] = updated;
            }
        }
    }
}

static fb_sparse_mat_t *make_sparse_z_a(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 2, 1, 2};
    double _Complex values[4] = {
        MAKE_CDOUBLE(1.0, 1.0),
        MAKE_CDOUBLE(2.0, -1.0),
        MAKE_CDOUBLE(3.0, 2.0),
        MAKE_CDOUBLE(4.0, 1.0),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_z_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_z_b(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 1, 0, 2};
    double _Complex values[4] = {
        MAKE_CDOUBLE(2.0, 0.5),
        MAKE_CDOUBLE(-1.0, 1.0),
        MAKE_CDOUBLE(1.0, -2.0),
        MAKE_CDOUBLE(3.0, 0.0),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t status = fb_sparse_z_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);

    return (status == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_z_syr2k_values(void) {
    const double _Complex dense_a[6] = {
        MAKE_CDOUBLE(1.0, 1.0), MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(2.0, -1.0),
        MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(3.0, 2.0), MAKE_CDOUBLE(4.0, 1.0),
    };
    const double _Complex dense_b[6] = {
        MAKE_CDOUBLE(2.0, 0.5),  MAKE_CDOUBLE(-1.0, 1.0), MAKE_CDOUBLE(0.0, 0.0),
        MAKE_CDOUBLE(1.0, -2.0), MAKE_CDOUBLE(0.0, 0.0),  MAKE_CDOUBLE(3.0, 0.0),
    };
    double _Complex c_initial[4] = {
        MAKE_CDOUBLE(1.0, 0.0),
        MAKE_CDOUBLE(0.5, -0.25),
        MAKE_CDOUBLE(0.5, -0.25),
        MAKE_CDOUBLE(2.0, 1.0),
    };
    double _Complex expected[4] = {0.0};
    double _Complex actual[4] = {0.0};
    double _Complex alpha = MAKE_CDOUBLE(0.5, -0.25);
    double _Complex beta = MAKE_CDOUBLE(0.25, 0.5);
    fb_sparse_mat_t *a = make_sparse_z_a();
    fb_sparse_mat_t *b = make_sparse_z_b();

    ASSERT_TRUE(a != NULL, "make_sparse_z_a non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_z_b non-null");

    ref_z_syr2k(dense_a, dense_b, 2, 3, alpha, beta, c_initial, expected, 2);
    memcpy(actual, c_initial, sizeof(actual));

    fb_status_t status = fb_sparse_z_syr2k(a, b, FB_SPARSE_FILL_UPPER, alpha, beta, actual, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "z_syr2k values status");
    assert_cdouble_matrix_close(actual, expected, 2, 2, 2, 1e-12, "z_syr2k values");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

static void test_fb_sparse_z_syr2k_invalid_ldc_rejected(void) {
    double _Complex actual[4] = {
        MAKE_CDOUBLE(1.0, 0.0),
        MAKE_CDOUBLE(0.5, -0.25),
        MAKE_CDOUBLE(0.5, -0.25),
        MAKE_CDOUBLE(2.0, 1.0),
    };
    double _Complex original[4] = {
        MAKE_CDOUBLE(1.0, 0.0),
        MAKE_CDOUBLE(0.5, -0.25),
        MAKE_CDOUBLE(0.5, -0.25),
        MAKE_CDOUBLE(2.0, 1.0),
    };
    fb_sparse_mat_t *a = make_sparse_z_a();
    fb_sparse_mat_t *b = make_sparse_z_b();

    ASSERT_TRUE(a != NULL, "make_sparse_z_a for invalid ldc non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_z_b for invalid ldc non-null");

    fb_status_t status = fb_sparse_z_syr2k(a, b, FB_SPARSE_FILL_UPPER,
                                           MAKE_CDOUBLE(0.5, -0.25), MAKE_CDOUBLE(0.25, 0.5), actual, 1);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "z_syr2k invalid ldc rejected");
    assert_cdouble_matrix_close(actual, original, 2, 2, 2, 1e-12, "z_syr2k unchanged");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

int main(void) {
    printf("=== fb_sparse_z_syr2k basic tests ===\n");
    test_fb_sparse_z_syr2k_values();
    test_fb_sparse_z_syr2k_invalid_ldc_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
