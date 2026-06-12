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

static void ref_z_syrk(const double _Complex *a, int rows, int cols, fb_sparse_operation_t op, double _Complex alpha,
                       double _Complex beta, const double _Complex *c_in, double _Complex *c_out, int ld) {
    int n = (op == FB_SPARSE_NON_TRANSPOSE) ? rows : cols;
    int inner = (op == FB_SPARSE_NON_TRANSPOSE) ? cols : rows;

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row <= col; ++row) {
            double _Complex dot = 0.0;
            for (int k = 0; k < inner; ++k) {
                double _Complex lhs = (op == FB_SPARSE_NON_TRANSPOSE) ? a[(row * cols) + k] : a[(k * cols) + row];
                double _Complex rhs = (op == FB_SPARSE_NON_TRANSPOSE) ? a[(col * cols) + k] : a[(k * cols) + col];
                dot += lhs * rhs;
            }
            double _Complex updated = (beta * c_in[row + (col * ld)]) + (alpha * dot);
            c_out[row + (col * ld)] = updated;
            if (row != col) {
                c_out[col + (row * ld)] = updated;
            }
        }
    }
}

static fb_sparse_mat_t *make_sparse_z_matrix(void) {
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

static void test_fb_sparse_z_syrk_transpose_values(void) {
    const double _Complex dense_a[6] = {
        MAKE_CDOUBLE(1.0, 1.0), MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(2.0, -1.0),
        MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(3.0, 2.0), MAKE_CDOUBLE(4.0, 1.0),
    };
    double _Complex c_initial[9] = {
        MAKE_CDOUBLE(2.0, 0.0),  MAKE_CDOUBLE(1.0, 1.0),  MAKE_CDOUBLE(-1.0, 2.0),
        MAKE_CDOUBLE(1.0, 1.0),  MAKE_CDOUBLE(3.0, -1.0), MAKE_CDOUBLE(0.5, -0.5),
        MAKE_CDOUBLE(-1.0, 2.0), MAKE_CDOUBLE(0.5, -0.5), MAKE_CDOUBLE(4.0, 0.5),
    };
    double _Complex expected[9] = {0.0};
    double _Complex actual[9] = {0.0};
    double _Complex alpha = MAKE_CDOUBLE(0.5, -0.25);
    double _Complex beta = MAKE_CDOUBLE(0.25, 0.5);
    fb_sparse_mat_t *mat = make_sparse_z_matrix();

    ASSERT_TRUE(mat != NULL, "make_sparse_z_matrix non-null");

    ref_z_syrk(dense_a, 2, 3, FB_SPARSE_TRANSPOSE, alpha, beta, c_initial, expected, 3);
    memcpy(actual, c_initial, sizeof(actual));

    fb_status_t status = fb_sparse_z_syrk(mat, FB_SPARSE_FILL_LOWER, FB_SPARSE_TRANSPOSE, alpha, beta, actual, 3);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "z_syrk transpose status");
    assert_cdouble_matrix_close(actual, expected, 3, 3, 3, 1e-12, "z_syrk transpose");

    fb_sparse_destroy(mat);
}

static void test_fb_sparse_z_syrk_conj_transpose_rejected(void) {
    double _Complex actual[9] = {
        MAKE_CDOUBLE(2.0, 0.0),  MAKE_CDOUBLE(1.0, 1.0),  MAKE_CDOUBLE(-1.0, 2.0),
        MAKE_CDOUBLE(1.0, 1.0),  MAKE_CDOUBLE(3.0, -1.0), MAKE_CDOUBLE(0.5, -0.5),
        MAKE_CDOUBLE(-1.0, 2.0), MAKE_CDOUBLE(0.5, -0.5), MAKE_CDOUBLE(4.0, 0.5),
    };
    double _Complex original[9] = {
        MAKE_CDOUBLE(2.0, 0.0),  MAKE_CDOUBLE(1.0, 1.0),  MAKE_CDOUBLE(-1.0, 2.0),
        MAKE_CDOUBLE(1.0, 1.0),  MAKE_CDOUBLE(3.0, -1.0), MAKE_CDOUBLE(0.5, -0.5),
        MAKE_CDOUBLE(-1.0, 2.0), MAKE_CDOUBLE(0.5, -0.5), MAKE_CDOUBLE(4.0, 0.5),
    };
    fb_sparse_mat_t *mat = make_sparse_z_matrix();

    ASSERT_TRUE(mat != NULL, "make_sparse_z_matrix for rejected op non-null");

    fb_status_t status = fb_sparse_z_syrk(mat, FB_SPARSE_FILL_UPPER, FB_SPARSE_CONJUGATE_TRANSPOSE,
                                          MAKE_CDOUBLE(1.0, 0.25), MAKE_CDOUBLE(0.5, -0.5), actual, 3);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_NOT_SUPPORTED, "z_syrk conj-transpose rejected");
    assert_cdouble_matrix_close(actual, original, 3, 3, 3, 1e-12, "z_syrk unchanged");

    fb_sparse_destroy(mat);
}

int main(void) {
    printf("=== fb_sparse_z_syrk basic tests ===\n");
    test_fb_sparse_z_syrk_transpose_values();
    test_fb_sparse_z_syrk_conj_transpose_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
