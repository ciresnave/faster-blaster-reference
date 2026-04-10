#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum {
    CBLAS_ROW_MAJOR = 101,
    CBLAS_COL_MAJOR = 102,
    CBLAS_LEFT = 141,
    CBLAS_RIGHT = 142,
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

static void assert_complex_close_d(double_complex actual, double_complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void assert_matrix_close_d(const double_complex *actual, const double_complex *expected, int m, int n, int lda,
                                  double tol, const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_d(actual[row + (col * lda)], expected[row + (col * m)], tol, label);
        }
    }
}

static void apply_trmm_expected_d(char side, char uplo, char transa, char diag, int m, int n, double_complex alpha,
                                  const double_complex *a, int lda, const double_complex *b, int ldb,
                                  double_complex *out) {
    int left = (side == 'L' || side == 'l');
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');
    int conjugate_transpose = (transa == 'C' || transa == 'c');

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double_complex sum = zc(0.0, 0.0);

            if (left) {
                for (int k = 0; k < m; ++k) {
                    double_complex a_val;

                    if (transa == 'N' || transa == 'n') {
                        a_val = triangular_dense_entry(a, lda, upper, unit_diag, row, k);
                    } else {
                        a_val = triangular_dense_entry(a, lda, upper, unit_diag, k, row);
                        if (conjugate_transpose) {
                            a_val = conj(a_val);
                        }
                    }

                    sum += a_val * b[k + (col * ldb)];
                }
            } else {
                for (int k = 0; k < n; ++k) {
                    double_complex a_val;

                    if (transa == 'N' || transa == 'n') {
                        a_val = triangular_dense_entry(a, lda, upper, unit_diag, k, col);
                    } else {
                        a_val = triangular_dense_entry(a, lda, upper, unit_diag, col, k);
                        if (conjugate_transpose) {
                            a_val = conj(a_val);
                        }
                    }

                    sum += b[row + (k * ldb)] * a_val;
                }
            }

            out[row + (col * m)] = alpha * sum;
        }
    }
}

static void test_ztrmm_alpha_zero_zeros_output(void) {
    TEST_SUITE("ZTRMM basic");
    TEST_CASE("cblas_ztrmm: alpha zero clears the output matrix");
    {
        double_complex a[4] = {zc(7.0, 2.0), zc(0.0, 0.0), zc(-1.0, 0.5), zc(3.0, -4.0)};
        double_complex b[4] = {zc(1.0, 2.0), zc(3.0, -1.0), zc(-2.0, 0.5), zc(4.0, 1.0)};
        double_complex expected[4] = {zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0)};

        cblas_ztrmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 2, 2, zc(0.0, 0.0), a, 2,
                    b, 2);
        assert_matrix_close_d(b, expected, 2, 2, 2, 1.0e-12, "alpha zero");
    }
}

static void test_ztrmm_left_upper_unit_diagonal(void) {
    TEST_CASE("cblas_ztrmm: left upper unit diagonal ignores stored diagonal values");
    {
        double_complex a[9] = {zc(9.0, 8.0), zc(0.0, 0.0),  zc(0.0, 0.0), zc(1.0, 2.0), zc(7.0, -6.0),
                               zc(0.0, 0.0), zc(-0.5, 1.5), zc(5.0, 4.0), zc(3.0, -2.0)};
        double_complex b[6] = {zc(1.0, -1.0), zc(2.0, 0.5), zc(-0.25, 3.0), zc(0.5, 1.0), zc(-1.0, 2.0), zc(3.0, -0.5)};
        double_complex original[6];
        double_complex expected[6];

        memcpy(original, b, sizeof(b));
        cblas_ztrmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, 2, zc(1.0, 0.0), a, 3, b,
                    3);
        apply_trmm_expected_d('L', 'U', 'N', 'U', 3, 2, zc(1.0, 0.0), a, 3, original, 3, expected);
        assert_matrix_close_d(b, expected, 3, 2, 3, 1.0e-12, "left unit diag");
    }
}

static void test_ztrmm_conj_trans_differs_from_transpose(void) {
    TEST_CASE("cblas_ztrmm: conjugate transpose differs from transpose");
    {
        double_complex a[9] = {zc(2.0, 1.0), zc(0.0, 0.0),   zc(0.0, 0.0),  zc(1.0, 3.0), zc(4.0, -2.0),
                               zc(0.0, 0.0), zc(-0.75, 2.5), zc(5.0, 0.25), zc(3.0, -1.5)};
        double_complex b_conj[6] = {zc(1.0, 2.0),  zc(-1.0, 0.5), zc(0.5, -3.0),
                                    zc(2.0, -1.0), zc(1.5, 0.25), zc(-0.5, 1.0)};
        double_complex b_trans[6];
        double_complex original[6];
        double_complex expected[6];

        memcpy(b_trans, b_conj, sizeof(b_conj));
        memcpy(original, b_conj, sizeof(b_conj));
        cblas_ztrmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, 2, zc(1.0, 0.0), a,
                    3, b_conj, 3);
        cblas_ztrmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 2, zc(1.0, 0.0), a, 3,
                    b_trans, 3);
        apply_trmm_expected_d('L', 'U', 'C', 'N', 3, 2, zc(1.0, 0.0), a, 3, original, 3, expected);

        assert_matrix_close_d(b_conj, expected, 3, 2, 3, 1.0e-12, "conj transpose");
        ASSERT_TRUE(fabs(creal(b_conj[0] - b_trans[0])) > 1.0e-12 || fabs(cimag(b_conj[0] - b_trans[0])) > 1.0e-12,
                    "ZTRMM conjugate transpose result must differ from plain transpose for complex entries");
    }
}

static void test_ztrmm_right_lower_nonunit(void) {
    TEST_CASE("cblas_ztrmm: right lower no-transpose matches explicit triangular multiply");
    {
        double_complex a[4] = {zc(2.0, 4.0), zc(1.0, -2.0), zc(0.0, 0.0), zc(3.0, 5.0)};
        double_complex b[6] = {zc(3.0, -1.0),  zc(-2.0, 0.5), zc(1.0, 2.0),
                               zc(0.25, -1.5), zc(2.5, 1.0),  zc(-0.75, 0.5)};
        double_complex original[6];
        double_complex expected[6];

        memcpy(original, b, sizeof(b));
        cblas_ztrmm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 2, zc(0.5, -0.25), a,
                    2, b, 3);
        apply_trmm_expected_d('R', 'L', 'N', 'N', 3, 2, zc(0.5, -0.25), a, 2, original, 3, expected);
        assert_matrix_close_d(b, expected, 3, 2, 3, 1.0e-12, "right lower");
    }
}

static void test_ztrmm_row_major_flips_side_uplo_and_transpose(void) {
    TEST_CASE("cblas_ztrmm: row-major left/upper/no-trans matches col-major right/lower/transpose for square matrices");
    {
        double_complex a[4] = {zc(2.0, 1.0), zc(-1.0, 0.5), zc(0.0, 0.0), zc(3.0, -2.0)};
        double_complex b_col[4] = {zc(1.0, -0.5), zc(-2.0, 3.0), zc(0.75, 1.25), zc(-1.5, 0.25)};
        double_complex b_row[4];

        memcpy(b_row, b_col, sizeof(b_col));
        cblas_ztrmm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 2, 2, zc(1.0, 0.0), a, 2,
                    b_col, 2);
        cblas_ztrmm(CBLAS_ROW_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 2, 2, zc(1.0, 0.0), a, 2,
                    b_row, 2);
        assert_matrix_close_d(b_row, b_col, 2, 2, 2, 1.0e-12, "row-major flip");
    }
}

int main(void) {
    srand(42);
    test_ztrmm_alpha_zero_zeros_output();
    test_ztrmm_left_upper_unit_diagonal();
    test_ztrmm_conj_trans_differs_from_transpose();
    test_ztrmm_right_lower_nonunit();
    test_ztrmm_row_major_flips_side_uplo_and_transpose();
    print_test_summary("ztrmm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
