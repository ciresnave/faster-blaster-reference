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

static void apply_trsm_operator_d(char side, char uplo, char transa, char diag, int m, int n, const double_complex *a,
                                  int lda, const double_complex *x, int ldx, double_complex *out) {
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

                    sum += a_val * x[k + (col * ldx)];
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

                    sum += x[row + (k * ldx)] * a_val;
                }
            }

            out[row + (col * m)] = sum;
        }
    }
}

static void test_ztrsm_alpha_zero_zeros_output(void) {
    TEST_SUITE("ZTRSM basic");
    TEST_CASE("cblas_ztrsm: alpha zero clears the output matrix without requiring A");
    {
        double_complex b[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(-INFINITY, NAN),
                               zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex expected[4] = {zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0)};

        cblas_ztrsm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 2, 2, zc(0.0, 0.0), NULL,
                    0, b, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected, 4, 0.0), "alpha zero");
    }
}

static void test_ztrsm_left_upper_unit_diagonal(void) {
    TEST_CASE("cblas_ztrsm: left upper unit diagonal ignores stored diagonal values");
    {
        double_complex a[9] = {zc(9.0, 8.0), zc(0.0, 0.0),  zc(0.0, 0.0), zc(1.0, 2.0), zc(7.0, -6.0),
                               zc(0.0, 0.0), zc(-0.5, 1.5), zc(5.0, 4.0), zc(3.0, -2.0)};
        double_complex rhs[6] = {zc(1.0, -1.0), zc(2.0, 0.5),  zc(-0.25, 3.0),
                                 zc(0.5, 1.0),  zc(-1.0, 2.0), zc(3.0, -0.5)};
        double_complex reconstructed[6];

        cblas_ztrsm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, 2, zc(1.0, 0.0), a, 3, rhs,
                    3);
        apply_trsm_operator_d('L', 'U', 'N', 'U', 3, 2, a, 3, rhs, 3, reconstructed);
        assert_matrix_close_d(
            reconstructed,
            (double_complex[]){zc(1.0, -1.0), zc(2.0, 0.5), zc(-0.25, 3.0), zc(0.5, 1.0), zc(-1.0, 2.0), zc(3.0, -0.5)},
            3, 2, 3, 1.0e-12, "left unit reconstruct");
    }
}

static void test_ztrsm_conj_trans_differs_from_transpose(void) {
    TEST_CASE("cblas_ztrsm: conjugate transpose solve differs from transpose");
    {
        double_complex a[9] = {zc(2.0, 1.0), zc(0.0, 0.0),   zc(0.0, 0.0),  zc(1.0, 3.0), zc(4.0, -2.0),
                               zc(0.0, 0.0), zc(-0.75, 2.5), zc(5.0, 0.25), zc(3.0, -1.5)};
        double_complex rhs_conj[6] = {zc(1.0, 2.0),  zc(-1.0, 0.5), zc(0.5, -3.0),
                                      zc(2.0, -1.0), zc(1.5, 0.25), zc(-0.5, 1.0)};
        double_complex rhs_trans[6];
        double_complex reconstructed[6];

        memcpy(rhs_trans, rhs_conj, sizeof(rhs_conj));
        cblas_ztrsm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, 2, zc(1.0, 0.0), a,
                    3, rhs_conj, 3);
        cblas_ztrsm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 2, zc(1.0, 0.0), a, 3,
                    rhs_trans, 3);
        apply_trsm_operator_d('L', 'U', 'C', 'N', 3, 2, a, 3, rhs_conj, 3, reconstructed);

        assert_matrix_close_d(
            reconstructed,
            (double_complex[]){zc(1.0, 2.0), zc(-1.0, 0.5), zc(0.5, -3.0), zc(2.0, -1.0), zc(1.5, 0.25), zc(-0.5, 1.0)},
            3, 2, 3, 1.0e-12, "conj reconstruct");
        ASSERT_TRUE(fabs(creal(rhs_conj[0] - rhs_trans[0])) > 1.0e-12 ||
                        fabs(cimag(rhs_conj[0] - rhs_trans[0])) > 1.0e-12,
                    "ZTRSM conjugate transpose solution must differ from plain transpose for complex entries");
    }
}

static void test_ztrsm_right_lower_nonunit(void) {
    TEST_CASE("cblas_ztrsm: right lower no-transpose matches explicit triangular solve");
    {
        double_complex a[4] = {zc(2.0, 4.0), zc(1.0, -2.0), zc(0.0, 0.0), zc(3.0, 5.0)};
        double_complex rhs[6] = {zc(3.0, -1.0),  zc(-2.0, 0.5), zc(1.0, 2.0),
                                 zc(0.25, -1.5), zc(2.5, 1.0),  zc(-0.75, 0.5)};
        double_complex expected[6];
        double_complex reconstructed[6];

        for (int idx = 0; idx < 6; ++idx) {
            expected[idx] = zc(0.5, -0.25) * rhs[idx];
        }

        cblas_ztrsm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 2, zc(0.5, -0.25), a,
                    2, rhs, 3);
        apply_trsm_operator_d('R', 'L', 'N', 'N', 3, 2, a, 2, rhs, 3, reconstructed);
        assert_matrix_close_d(reconstructed, expected, 3, 2, 3, 1.0e-10, "right lower reconstruct");
    }
}

static void test_ztrsm_row_major_flips_side_uplo_and_transpose(void) {
    TEST_CASE("cblas_ztrsm: row-major left/upper/no-trans matches col-major right/lower/transpose for square matrices");
    {
        double_complex a[4] = {zc(2.0, 1.0), zc(-1.0, 0.5), zc(0.0, 0.0), zc(3.0, -2.0)};
        double_complex rhs_col[4] = {zc(1.0, -0.5), zc(-2.0, 3.0), zc(0.75, 1.25), zc(-1.5, 0.25)};
        double_complex rhs_row[4];

        memcpy(rhs_row, rhs_col, sizeof(rhs_col));
        cblas_ztrsm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 2, 2, zc(1.0, 0.0), a, 2,
                    rhs_col, 2);
        cblas_ztrsm(CBLAS_ROW_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 2, 2, zc(1.0, 0.0), a, 2,
                    rhs_row, 2);
        assert_matrix_close_d(rhs_row, rhs_col, 2, 2, 2, 1.0e-12, "row-major flip");
    }
}

static void test_ztrsm_zero_dimension_quick_return_leaves_b_unchanged(void) {
    TEST_CASE("cblas_ztrsm: zero dimension quick return leaves B unchanged");
    {
        double_complex a[4] = {zc(7.0, 2.0), zc(0.0, 0.0), zc(-1.0, 0.5), zc(3.0, -4.0)};
        double_complex b[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(-INFINITY, NAN),
                               zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex original[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(-INFINITY, NAN),
                                      zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};

        cblas_ztrsm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, 2, zc(1.5, -0.25), a,
                    2, b, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(b, original, 4, 0.0), "zero dimension");
    }
}

static void test_ztrsm_invalid_ldb_leaves_b_unchanged(void) {
    TEST_CASE("cblas_ztrsm: invalid ldb leaves B unchanged");
    {
        double_complex a[4] = {zc(7.0, 2.0), zc(0.0, 0.0), zc(-1.0, 0.5), zc(3.0, -4.0)};
        double_complex b[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(-INFINITY, NAN),
                               zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex original[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(-INFINITY, NAN),
                                      zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};

        cblas_ztrsm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 2, 2, zc(1.5, -0.25), a,
                    2, b, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(b, original, 4, 0.0), "invalid ldb");
    }
}

static void test_ztrsm_offset_submatrices_reconstruct_scaled_rhs(void) {
    TEST_CASE("cblas_ztrsm: offset submatrices with non-unit leading dimensions reconstruct scaled rhs");
    {
        int m = 2;
        int n = 2;
        int lda = 4;
        int ldb = 4;
        double_complex alpha = zc(1.25, -0.5);
        double_complex a_storage[10] = {zc(50.0, 0.0), zc(2.0, 1.0),  zc(51.0, 0.0), zc(52.0, 0.0), zc(53.0, 0.0),
                                        zc(-1.0, 0.5), zc(3.0, -2.0), zc(54.0, 0.0), zc(55.0, 0.0), zc(56.0, 0.0)};
        double_complex b_storage[10] = {zc(60.0, 0.0),  zc(1.0, -0.5),  zc(-2.0, 3.0), zc(61.0, 0.0), zc(62.0, 0.0),
                                        zc(0.75, 1.25), zc(-1.5, 0.25), zc(63.0, 0.0), zc(64.0, 0.0), zc(65.0, 0.0)};
        double_complex a_expected[10];
        double_complex b_expected[10];
        double_complex expected[4];
        double_complex reconstructed[4];
        double_complex original_storage[10];

        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        memcpy(original_storage, b_storage, sizeof(b_storage));
        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < m; ++row) {
                expected[row + (col * m)] = alpha * original_storage[1 + row + (col * ldb)];
            }
        }

        cblas_ztrsm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, m, n, alpha,
                    &a_storage[1], lda, &b_storage[1], ldb);
        apply_trsm_operator_d('L', 'U', 'N', 'N', m, n, &a_storage[1], lda, &b_storage[1], ldb, reconstructed);
        b_expected[1] = b_storage[1];
        b_expected[2] = b_storage[2];
        b_expected[5] = b_storage[5];
        b_expected[6] = b_storage[6];

        assert_matrix_close_d(reconstructed, expected, m, n, m, 1.0e-12, "offset reconstruct");
        ASSERT_TRUE(compare_complex_double_array_ieee(a_storage, a_expected, 10, 0.0),
                    "offset submatrix A storage preserved");
        ASSERT_TRUE(compare_complex_double_array_ieee(b_storage, b_expected, 10, 0.0),
                    "offset submatrix outer B storage preserved");
    }
}

int main(void) {
    srand(42);
    test_ztrsm_alpha_zero_zeros_output();
    test_ztrsm_left_upper_unit_diagonal();
    test_ztrsm_conj_trans_differs_from_transpose();
    test_ztrsm_right_lower_nonunit();
    test_ztrsm_row_major_flips_side_uplo_and_transpose();
    test_ztrsm_zero_dimension_quick_return_leaves_b_unchanged();
    test_ztrsm_invalid_ldb_leaves_b_unchanged();
    test_ztrsm_offset_submatrices_reconstruct_scaled_rhs();
    print_test_summary("ztrsm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
