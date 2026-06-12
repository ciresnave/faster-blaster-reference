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

static double_complex triangular_banded_entry(const double_complex *a, int lda, int k, int upper, int unit_diag,
                                              int row, int col) {
    if (row == col) {
        if (unit_diag) {
            return zc(1.0, 0.0);
        }

        return upper ? a[k + (col * lda)] : a[col * lda];
    }

    if (upper) {
        if (row < col && (col - row) <= k) {
            return a[(k + row - col) + (col * lda)];
        }
    } else {
        if (row > col && (row - col) <= k) {
            return a[(row - col) + (col * lda)];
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

static void gather_vector_d(const double_complex *x, int n, int incx, double_complex *dense) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        dense[i] = x[x_start + (i * incx)];
    }
}

static void scatter_vector_d(const double_complex *dense, int n, int incx, double_complex *x) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        x[x_start + (i * incx)] = dense[i];
    }
}

static void apply_tbmv_expected_d(char uplo, char trans, char diag, int n, int k, const double_complex *a, int lda,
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
                a_val = triangular_banded_entry(a, lda, k, upper, unit_diag, row, col);
            } else {
                a_val = triangular_banded_entry(a, lda, k, upper, unit_diag, col, row);
                if (conjugate_transpose) {
                    a_val = conj(a_val);
                }
            }

            sum += a_val * x[x_start + (col * incx)];
        }

        expected[x_start + (row * incx)] = sum;
    }
}

static void test_ztbmv_upper_unit_diagonal_ignores_stored_diagonal(void) {
    TEST_SUITE("ZTBMV basic");
    TEST_CASE("cblas_ztbmv: unit diagonal ignores stored upper-band diagonal values");
    {
        double_complex a[6] = {zc(0.0, 0.0), zc(9.0, 8.0), zc(1.0, 2.0), zc(7.0, -6.0), zc(-0.5, 1.5), zc(5.0, 4.0)};
        double_complex x[3] = {zc(1.0, -1.0), zc(2.0, 0.5), zc(-0.25, 3.0)};
        double_complex expected[3];

        apply_tbmv_expected_d('U', 'N', 'U', 3, 1, a, 2, x, 1, expected);
        cblas_ztbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, 1, a, 2, x, 1);
        assert_vector_close_d(x, expected, 3, 1, 1.0e-12, "unit diag");
    }
}

static void test_ztbmv_conj_trans_differs_from_transpose(void) {
    TEST_CASE("cblas_ztbmv: conjugate transpose conjugates off-diagonal band entries");
    {
        double_complex a[6] = {zc(0.0, 0.0), zc(2.0, 1.0), zc(1.0, 3.0), zc(4.0, -2.0), zc(-0.75, 2.5), zc(5.0, 0.25)};
        double_complex x[3] = {zc(1.0, 2.0), zc(-1.0, 0.5), zc(0.5, -3.0)};
        double_complex expected[3];
        double_complex transpose_like[3];

        apply_tbmv_expected_d('U', 'C', 'N', 3, 1, a, 2, x, 1, expected);
        apply_tbmv_expected_d('U', 'T', 'N', 3, 1, a, 2, x, 1, transpose_like);

        cblas_ztbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, x, 1);
        assert_vector_close_d(x, expected, 3, 1, 1.0e-12, "conj trans");
        ASSERT_TRUE(fabs(creal(expected[0] - transpose_like[0])) > 1.0e-12 ||
                        fabs(cimag(expected[0] - transpose_like[0])) > 1.0e-12,
                    "ZTBMV conjugate transpose must differ from plain transpose for complex bands");
    }
}

static void test_ztbmv_lower_negative_stride(void) {
    TEST_CASE("cblas_ztbmv: lower-band no-transpose supports negative stride");
    {
        double_complex a[6] = {zc(2.0, 4.0), zc(1.0, -2.0), zc(3.0, 5.0), zc(-1.5, 0.75), zc(6.0, 8.0), zc(0.0, 0.0)};
        double_complex x[3] = {zc(3.0, -1.0), zc(-2.0, 0.5), zc(1.0, 2.0)};
        double_complex expected[3];

        apply_tbmv_expected_d('L', 'N', 'N', 3, 1, a, 2, x, -1, expected);
        cblas_ztbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, x, -1);
        assert_vector_close_d(x, expected, 3, -1, 1.0e-12, "lower neg stride");
    }
}

static void test_ztbmv_row_major_flips_uplo_and_transpose(void) {
    TEST_CASE("cblas_ztbmv: row-major upper/no-trans matches lower/transpose col-major");
    {
        double_complex a_lower[6] = {zc(2.0, 1.0),   zc(-1.0, 0.5), zc(3.0, -2.0),
                                     zc(0.75, 1.25), zc(4.0, 0.5),  zc(0.0, 0.0)};
        double_complex x_col[3] = {zc(1.0, -0.5), zc(-2.0, 3.0), zc(0.75, 1.25)};
        double_complex x_row[3];

        memcpy(x_row, x_col, sizeof(x_col));
        cblas_ztbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 1, a_lower, 2, x_col, 1);
        cblas_ztbmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 1, a_lower, 2, x_row, 1);
        assert_vector_close_d(x_row, x_col, 3, 1, 1.0e-12, "row-major flip");
    }
}

static void test_ztbmv_k_equals_zero_uses_diagonal_only(void) {
    TEST_CASE("cblas_ztbmv: k = 0 diagonal-only band uses only diagonal entries");
    {
        double_complex a[3] = {zc(2.0, -1.0), zc(-3.0, 0.5), zc(4.5, 2.0)};
        double_complex x[3] = {zc(1.5, -0.25), zc(-2.0, 3.0), zc(0.25, 1.0)};
        double_complex expected[3];

        apply_tbmv_expected_d('L', 'N', 'N', 3, 0, a, 1, x, 1, expected);
        cblas_ztbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 0, a, 1, x, 1);
        assert_vector_close_d(x, expected, 3, 1, 1.0e-12, "k=0 diagonal");
    }
}

static void test_ztbmv_zero_dimension_quick_return_leaves_x_unchanged(void) {
    TEST_CASE("cblas_ztbmv: zero-dimension quick return leaves x unchanged");
    {
        double_complex a[1] = {zc(NAN, -INFINITY)};
        double_complex x[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex original[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};

        cblas_ztbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, 0, a, 1, x, 1);
        ASSERT_TRUE(compare_complex_double_array_ieee(x, original, 3, 0.0), "zero-dimension x");
    }
}

static void test_ztbmv_offset_storage_window_matches_expected(void) {
    TEST_CASE("cblas_ztbmv: offset storage window with stride two matches expected result");
    {
        double_complex a[6] = {zc(0.0, 0.0), zc(2.0, 1.0), zc(1.0, 3.0), zc(4.0, -2.0), zc(-0.75, 2.5), zc(5.0, 0.25)};
        double_complex x_storage[7] = {zc(-9.0, 1.0), zc(1.0, 2.0),  zc(8.0, -3.0), zc(-1.0, 0.5),
                                       zc(7.0, 4.0),  zc(0.5, -3.0), zc(6.0, 6.0)};
        double_complex x_dense[3];
        double_complex expected[3];
        double_complex expected_storage[7];

        gather_vector_d(&x_storage[1], 3, 2, x_dense);
        apply_tbmv_expected_d('U', 'C', 'N', 3, 1, a, 2, x_dense, 1, expected);
        memcpy(expected_storage, x_storage, sizeof(x_storage));
        scatter_vector_d(expected, 3, 2, &expected_storage[1]);

        cblas_ztbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, &x_storage[1], 2);
        assert_vector_close_d(&x_storage[1], &expected_storage[1], 3, 2, 1.0e-12, "offset window");
        assert_complex_close_d(x_storage[0], zc(-9.0, 1.0), 1.0e-12, "offset guard before");
        assert_complex_close_d(x_storage[6], zc(6.0, 6.0), 1.0e-12, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_ztbmv_upper_unit_diagonal_ignores_stored_diagonal();
    test_ztbmv_conj_trans_differs_from_transpose();
    test_ztbmv_lower_negative_stride();
    test_ztbmv_row_major_flips_uplo_and_transpose();
    test_ztbmv_k_equals_zero_uses_diagonal_only();
    test_ztbmv_zero_dimension_quick_return_leaves_x_unchanged();
    test_ztbmv_offset_storage_window_matches_expected();
    print_test_summary("ztbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
