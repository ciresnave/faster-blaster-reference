#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum {
    CBLAS_ROW_MAJOR = 101,
    CBLAS_COL_MAJOR = 102,
    CBLAS_NO_TRANS = 111,
    CBLAS_TRANS = 112,
    CBLAS_CONJ_TRANS = 113,
    CBLAS_UPPER = 121,
    CBLAS_LOWER = 122,
    CBLAS_NON_UNIT = 131,
    CBLAS_UNIT = 132
};

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static double_complex triangular_packed_entry(const double_complex *ap, int n, int upper, int unit_diag, int row,
                                              int col) {
    if (row == col) {
        if (unit_diag) {
            return zc(1.0, 0.0);
        }

        if (upper) {
            return ap[((col * (col + 1)) / 2) + row];
        }

        return ap[(col * n) - ((col * (col - 1)) / 2) + (row - col)];
    }

    if (upper) {
        if (row < col) {
            return ap[((col * (col + 1)) / 2) + row];
        }
    } else {
        if (row > col) {
            return ap[(col * n) - ((col * (col - 1)) / 2) + (row - col)];
        }
    }

    return zc(0.0, 0.0);
}

static void assert_complex_close_d(double_complex actual, double_complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void assert_vector_close_d(const double_complex *actual, const double_complex *expected, int n, int incx,
                                  double tol, const char *prefix) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s x[%d]", prefix, i);
        assert_complex_close_d(actual[x_start + (i * incx)], expected[x_start + (i * incx)], tol, label);
    }
}

static void apply_tpmv_expected_d(char uplo, char trans, char diag, int n, const double_complex *ap,
                                  const double_complex *x, int incx, double_complex *expected) {
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int conjugate_transpose = (trans == 'C' || trans == 'c');

    for (int row = 0; row < n; ++row) {
        double_complex sum = zc(0.0, 0.0);

        for (int col = 0; col < n; ++col) {
            double_complex a_val;

            if (trans == 'N' || trans == 'n') {
                a_val = triangular_packed_entry(ap, n, upper, unit_diag, row, col);
            } else {
                a_val = triangular_packed_entry(ap, n, upper, unit_diag, col, row);
                if (conjugate_transpose) {
                    a_val = conj(a_val);
                }
            }

            sum += a_val * x[x_start + (col * incx)];
        }

        expected[x_start + (row * incx)] = sum;
    }
}

static void test_ztpmv_upper_unit_diagonal_ignores_stored_diagonal(void) {
    TEST_SUITE("ZTPMV basic");
    TEST_CASE("cblas_ztpmv: unit diagonal ignores stored upper packed diagonal values");
    {
        double_complex ap[6] = {zc(9.0, 8.0), zc(1.0, 2.0), zc(7.0, -6.0), zc(-0.5, 1.5), zc(5.0, 4.0), zc(3.0, -2.0)};
        double_complex x[3] = {zc(1.0, -1.0), zc(2.0, 0.5), zc(-0.25, 3.0)};
        double_complex expected[3];

        apply_tpmv_expected_d('U', 'N', 'U', 3, ap, x, 1, expected);
        cblas_ztpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, ap, x, 1);
        assert_vector_close_d(x, expected, 3, 1, 1.0e-12, "unit diag");
    }
}

static void test_ztpmv_conj_trans_differs_from_transpose(void) {
    TEST_CASE("cblas_ztpmv: conjugate transpose conjugates packed off-diagonal entries");
    {
        double_complex ap[6] = {zc(2.0, 1.0),   zc(1.0, 3.0),  zc(4.0, -2.0),
                                zc(-0.75, 2.5), zc(5.0, 0.25), zc(3.0, -1.5)};
        double_complex x[3] = {zc(1.0, 2.0), zc(-1.0, 0.5), zc(0.5, -3.0)};
        double_complex expected[3];
        double_complex transpose_like[3];

        apply_tpmv_expected_d('U', 'C', 'N', 3, ap, x, 1, expected);
        apply_tpmv_expected_d('U', 'T', 'N', 3, ap, x, 1, transpose_like);

        cblas_ztpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, ap, x, 1);
        assert_vector_close_d(x, expected, 3, 1, 1.0e-12, "conj trans");
        ASSERT_TRUE(fabs(creal(expected[0] - transpose_like[0])) > 1.0e-12 ||
                        fabs(cimag(expected[0] - transpose_like[0])) > 1.0e-12,
                    "ZTPMV conjugate transpose must differ from plain transpose for complex packed entries");
    }
}

static void test_ztpmv_lower_negative_stride(void) {
    TEST_CASE("cblas_ztpmv: lower packed no-transpose supports negative stride");
    {
        double_complex ap[6] = {zc(2.0, 4.0), zc(1.0, -2.0), zc(3.0, 5.0), zc(-1.5, 0.75), zc(6.0, 8.0), zc(4.0, -1.0)};
        double_complex x[3] = {zc(3.0, -1.0), zc(-2.0, 0.5), zc(1.0, 2.0)};
        double_complex expected[3];

        apply_tpmv_expected_d('L', 'N', 'N', 3, ap, x, -1, expected);
        cblas_ztpmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, ap, x, -1);
        assert_vector_close_d(x, expected, 3, -1, 1.0e-12, "lower neg stride");
    }
}

static void test_ztpmv_row_major_flips_uplo_and_transpose(void) {
    TEST_CASE("cblas_ztpmv: row-major upper/no-trans matches lower/transpose col-major");
    {
        double_complex ap_lower[6] = {zc(2.0, 1.0),   zc(-1.0, 0.5), zc(3.0, -2.0),
                                      zc(0.75, 1.25), zc(4.0, 0.5),  zc(5.0, -0.75)};
        double_complex x_col[3] = {zc(1.0, -0.5), zc(-2.0, 3.0), zc(0.75, 1.25)};
        double_complex x_row[3];

        memcpy(x_row, x_col, sizeof(x_col));
        cblas_ztpmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, ap_lower, x_col, 1);
        cblas_ztpmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, ap_lower, x_row, 1);
        assert_vector_close_d(x_row, x_col, 3, 1, 1.0e-12, "row-major flip");
    }
}

int main(void) {
    srand(42);
    test_ztpmv_upper_unit_diagonal_ignores_stored_diagonal();
    test_ztpmv_conj_trans_differs_from_transpose();
    test_ztpmv_lower_negative_stride();
    test_ztpmv_row_major_flips_uplo_and_transpose();
    print_test_summary("ztpmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
