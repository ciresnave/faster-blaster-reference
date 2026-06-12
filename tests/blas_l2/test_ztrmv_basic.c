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

static double_complex triangular_dense_entry(const double_complex *a, int lda, int upper, int unit_diag, int row,
                                             int col) {
    if (row == col) {
        return unit_diag ? zc(1.0, 0.0) : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : zc(0.0, 0.0);
    }

    return (row > col) ? a[row + (col * lda)] : zc(0.0, 0.0);
}

static void gather_vector_d(const double_complex *x, int n, int incx, double_complex *dense) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        dense[i] = x[x_start + (i * incx)];
    }
}

static void assert_complex_close_d(double_complex actual, double_complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void assert_dense_vector_close_d(const double_complex *actual, const double_complex *expected, int n, double tol,
                                        const char *prefix) {
    for (int i = 0; i < n; ++i) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, i);
        assert_complex_close_d(actual[i], expected[i], tol, label);
    }
}

static void apply_trmv_operator_d(char uplo, char trans, char diag, int n, const double_complex *a, int lda,
                                  const double_complex *x, int incx, double_complex *out_dense) {
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int conjugate_transpose = (trans == 'C' || trans == 'c');

    for (int row = 0; row < n; ++row) {
        double_complex sum = zc(0.0, 0.0);

        for (int col = 0; col < n; ++col) {
            double_complex a_val;

            if (trans == 'N' || trans == 'n') {
                a_val = triangular_dense_entry(a, lda, upper, unit_diag, row, col);
            } else {
                a_val = triangular_dense_entry(a, lda, upper, unit_diag, col, row);
                if (conjugate_transpose) {
                    a_val = conj(a_val);
                }
            }

            sum += a_val * x[x_start + (col * incx)];
        }

        out_dense[row] = sum;
    }
}

static void test_ztrmv_upper_unit_diagonal_ignores_stored_diagonal(void) {
    TEST_SUITE("ZTRMV basic");
    TEST_CASE("cblas_ztrmv: upper unit diagonal ignores stored dense diagonal values");
    {
        double_complex a[9] = {zc(9.0, 8.0), zc(0.0, 0.0),  zc(0.0, 0.0), zc(1.0, 2.0), zc(7.0, -6.0),
                               zc(0.0, 0.0), zc(-0.5, 1.5), zc(5.0, 4.0), zc(3.0, -2.0)};
        double_complex x[3] = {zc(1.0, -1.0), zc(2.0, 0.5), zc(-0.25, 3.0)};
        double_complex original[3];
        double_complex result[3];

        memcpy(original, x, sizeof(x));
        cblas_ztrmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, a, 3, x, 1);
        apply_trmv_operator_d('U', 'N', 'U', 3, a, 3, original, 1, result);
        assert_dense_vector_close_d(x, result, 3, 1.0e-12, "unit diag result");
    }
}

static void test_ztrmv_conj_trans_differs_from_transpose(void) {
    TEST_CASE("cblas_ztrmv: conjugate transpose differs from transpose");
    {
        double_complex a[9] = {zc(2.0, 1.0), zc(0.0, 0.0),   zc(0.0, 0.0),  zc(1.0, 3.0), zc(4.0, -2.0),
                               zc(0.0, 0.0), zc(-0.75, 2.5), zc(5.0, 0.25), zc(3.0, -1.5)};
        double_complex x_conj[3] = {zc(1.0, 2.0), zc(-1.0, 0.5), zc(0.5, -3.0)};
        double_complex x_trans[3];
        double_complex original[3];
        double_complex expected[3];

        memcpy(x_trans, x_conj, sizeof(x_conj));
        memcpy(original, x_conj, sizeof(x_conj));
        cblas_ztrmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, a, 3, x_conj, 1);
        cblas_ztrmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, a, 3, x_trans, 1);
        apply_trmv_operator_d('U', 'C', 'N', 3, a, 3, original, 1, expected);

        assert_dense_vector_close_d(x_conj, expected, 3, 1.0e-12, "conj transpose result");
        ASSERT_TRUE(fabs(creal(x_conj[0] - x_trans[0])) > 1.0e-12 || fabs(cimag(x_conj[0] - x_trans[0])) > 1.0e-12,
                    "ZTRMV conjugate transpose result must differ from plain transpose for complex entries");
    }
}

static void test_ztrmv_lower_negative_stride(void) {
    TEST_CASE("cblas_ztrmv: lower triangular no-transpose supports negative stride");
    {
        double_complex a[9] = {zc(2.0, 4.0), zc(1.0, -2.0), zc(-1.5, 0.75), zc(0.0, 0.0), zc(3.0, 5.0),
                               zc(6.0, 8.0), zc(0.0, 0.0),  zc(0.0, 0.0),   zc(4.0, -1.0)};
        double_complex x[3] = {zc(3.0, -1.0), zc(-2.0, 0.5), zc(1.0, 2.0)};
        double_complex original[3];
        double_complex gathered[3];
        double_complex result[3];

        memcpy(original, x, sizeof(x));
        cblas_ztrmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, a, 3, x, -1);
        apply_trmv_operator_d('L', 'N', 'N', 3, a, 3, original, -1, result);
        gather_vector_d(x, 3, -1, gathered);
        assert_dense_vector_close_d(gathered, result, 3, 1.0e-12, "lower neg stride result");
    }
}

static void test_ztrmv_row_major_flips_uplo_and_transpose(void) {
    TEST_CASE("cblas_ztrmv: row-major upper/no-trans matches lower/transpose col-major");
    {
        double_complex a_lower[9] = {zc(2.0, 1.0), zc(-1.0, 0.5), zc(0.75, 1.25), zc(0.0, 0.0),  zc(3.0, -2.0),
                                     zc(4.0, 0.5), zc(0.0, 0.0),  zc(0.0, 0.0),   zc(5.0, -0.75)};
        double_complex x_col[3] = {zc(1.0, -0.5), zc(-2.0, 3.0), zc(0.75, 1.25)};
        double_complex x_row[3];

        memcpy(x_row, x_col, sizeof(x_col));
        cblas_ztrmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, a_lower, 3, x_col, 1);
        cblas_ztrmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, a_lower, 3, x_row, 1);
        assert_dense_vector_close_d(x_row, x_col, 3, 1.0e-12, "row-major flip");
    }
}

static void test_ztrmv_zero_dimension_quick_return_leaves_x_unchanged(void) {
    TEST_CASE("cblas_ztrmv: zero-dimension quick return leaves x unchanged");
    {
        double_complex a[1] = {zc(NAN, -INFINITY)};
        double_complex x[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex original[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};

        cblas_ztrmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, a, 1, x, 1);
        ASSERT_TRUE(compare_complex_double_array_ieee(x, original, 3, 0.0), "zero-dimension x");
    }
}

static void test_ztrmv_offset_storage_window_matches_expected(void) {
    TEST_CASE("cblas_ztrmv: offset storage window with stride two matches expected result");
    {
        double_complex a[9] = {zc(2.0, 1.0), zc(0.0, 0.0),   zc(0.0, 0.0),  zc(1.0, 3.0), zc(4.0, -2.0),
                               zc(0.0, 0.0), zc(-0.75, 2.5), zc(5.0, 0.25), zc(3.0, -1.5)};
        double_complex x_storage[7] = {zc(-9.0, 1.0), zc(1.0, 2.0),  zc(8.0, -3.0), zc(-1.0, 0.5),
                                       zc(7.0, 4.0),  zc(0.5, -3.0), zc(6.0, 6.0)};
        double_complex x_dense[3];
        double_complex actual_dense[3];
        double_complex expected[3];

        gather_vector_d(&x_storage[1], 3, 2, x_dense);
        apply_trmv_operator_d('U', 'C', 'N', 3, a, 3, x_dense, 1, expected);

        cblas_ztrmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, a, 3, &x_storage[1], 2);
        gather_vector_d(&x_storage[1], 3, 2, actual_dense);
        assert_dense_vector_close_d(actual_dense, expected, 3, 1.0e-12, "offset window");
        assert_complex_close_d(x_storage[0], zc(-9.0, 1.0), 1.0e-12, "offset guard before");
        assert_complex_close_d(x_storage[6], zc(6.0, 6.0), 1.0e-12, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_ztrmv_upper_unit_diagonal_ignores_stored_diagonal();
    test_ztrmv_conj_trans_differs_from_transpose();
    test_ztrmv_lower_negative_stride();
    test_ztrmv_row_major_flips_uplo_and_transpose();
    test_ztrmv_zero_dimension_quick_return_leaves_x_unchanged();
    test_ztrmv_offset_storage_window_matches_expected();
    print_test_summary("ztrmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
