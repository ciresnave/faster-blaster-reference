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

static void apply_tbmv_operator_d(char uplo, char trans, char diag, int n, int k, const double_complex *a, int lda,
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
                a_val = triangular_banded_entry(a, lda, k, upper, unit_diag, row, col);
            } else {
                a_val = triangular_banded_entry(a, lda, k, upper, unit_diag, col, row);
                if (conjugate_transpose) {
                    a_val = conj(a_val);
                }
            }

            sum += a_val * x[x_start + (col * incx)];
        }

        out_dense[row] = sum;
    }
}

static void test_ztbsv_upper_unit_diagonal_ignores_stored_diagonal(void) {
    TEST_SUITE("ZTBSV basic");
    TEST_CASE("cblas_ztbsv: upper unit diagonal ignores stored diagonal values");
    {
        double_complex a[6] = {zc(0.0, 0.0), zc(9.0, 8.0), zc(1.0, 2.0), zc(7.0, -6.0), zc(-0.5, 1.5), zc(5.0, 4.0)};
        double_complex rhs[3] = {zc(1.0, -1.0), zc(2.0, 0.5), zc(-0.25, 3.0)};
        double_complex reconstructed[3];

        cblas_ztbsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, 1, a, 2, rhs, 1);
        apply_tbmv_operator_d('U', 'N', 'U', 3, 1, a, 2, rhs, 1, reconstructed);
        assert_dense_vector_close_d(reconstructed, (double_complex[]){zc(1.0, -1.0), zc(2.0, 0.5), zc(-0.25, 3.0)}, 3,
                                    1.0e-12, "unit diag reconstruct");
    }
}

static void test_ztbsv_conj_trans_differs_from_transpose(void) {
    TEST_CASE("cblas_ztbsv: conjugate transpose solve differs from transpose");
    {
        double_complex a[6] = {zc(0.0, 0.0), zc(2.0, 1.0), zc(1.0, 3.0), zc(4.0, -2.0), zc(-0.75, 2.5), zc(5.0, 0.25)};
        double_complex rhs_conj[3] = {zc(1.0, 2.0), zc(-1.0, 0.5), zc(0.5, -3.0)};
        double_complex rhs_trans[3];
        double_complex reconstructed[3];
        double_complex solved_conj[3];
        double_complex solved_trans[3];

        memcpy(rhs_trans, rhs_conj, sizeof(rhs_conj));
        cblas_ztbsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, rhs_conj, 1);
        cblas_ztbsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, rhs_trans, 1);
        apply_tbmv_operator_d('U', 'C', 'N', 3, 1, a, 2, rhs_conj, 1, reconstructed);
        gather_vector_d(rhs_conj, 3, 1, solved_conj);
        gather_vector_d(rhs_trans, 3, 1, solved_trans);

        assert_dense_vector_close_d(reconstructed, (double_complex[]){zc(1.0, 2.0), zc(-1.0, 0.5), zc(0.5, -3.0)}, 3,
                                    1.0e-12, "conj reconstruct");
        ASSERT_TRUE(fabs(creal(solved_conj[0] - solved_trans[0])) > 1.0e-12 ||
                        fabs(cimag(solved_conj[0] - solved_trans[0])) > 1.0e-12,
                    "ZTBSV conjugate transpose solution must differ from plain transpose for complex bands");
    }
}

static void test_ztbsv_lower_negative_stride(void) {
    TEST_CASE("cblas_ztbsv: lower-band no-transpose supports negative stride");
    {
        double_complex a[6] = {zc(2.0, 4.0), zc(1.0, -2.0), zc(3.0, 5.0), zc(-1.5, 0.75), zc(6.0, 8.0), zc(0.0, 0.0)};
        double_complex rhs[3] = {zc(3.0, -1.0), zc(-2.0, 0.5), zc(1.0, 2.0)};
        double_complex reconstructed[3];

        cblas_ztbsv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, rhs, -1);
        apply_tbmv_operator_d('L', 'N', 'N', 3, 1, a, 2, rhs, -1, reconstructed);
        assert_dense_vector_close_d(reconstructed, (double_complex[]){zc(1.0, 2.0), zc(-2.0, 0.5), zc(3.0, -1.0)}, 3,
                                    1.0e-12, "lower neg stride reconstruct");
    }
}

static void test_ztbsv_row_major_flips_uplo_and_transpose(void) {
    TEST_CASE("cblas_ztbsv: row-major upper/no-trans matches lower/transpose col-major");
    {
        double_complex a_lower[6] = {zc(2.0, 1.0),   zc(-1.0, 0.5), zc(3.0, -2.0),
                                     zc(0.75, 1.25), zc(4.0, 0.5),  zc(0.0, 0.0)};
        double_complex x_col[3] = {zc(1.0, -0.5), zc(-2.0, 3.0), zc(0.75, 1.25)};
        double_complex x_row[3];
        double_complex col_dense[3];
        double_complex row_dense[3];

        memcpy(x_row, x_col, sizeof(x_col));
        cblas_ztbsv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 1, a_lower, 2, x_col, 1);
        cblas_ztbsv(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 1, a_lower, 2, x_row, 1);
        gather_vector_d(x_col, 3, 1, col_dense);
        gather_vector_d(x_row, 3, 1, row_dense);
        assert_dense_vector_close_d(row_dense, col_dense, 3, 1.0e-12, "row-major flip");
    }
}

static void test_ztbsv_k_equals_zero_solves_diagonal_only_system(void) {
    TEST_CASE("cblas_ztbsv: k = 0 diagonal-only solve reconstructs rhs");
    {
        double_complex a[3] = {zc(2.0, -1.0), zc(-3.0, 0.5), zc(4.0, 2.0)};
        double_complex rhs[3] = {zc(3.0, 1.0), zc(6.0, -2.0), zc(-2.0, 0.25)};
        double_complex reconstructed[3];

        cblas_ztbsv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 0, a, 1, rhs, 1);
        apply_tbmv_operator_d('L', 'N', 'N', 3, 0, a, 1, rhs, 1, reconstructed);
        assert_dense_vector_close_d(reconstructed, (double_complex[]){zc(3.0, 1.0), zc(6.0, -2.0), zc(-2.0, 0.25)}, 3,
                                    1.0e-12, "k=0 diagonal reconstruct");
    }
}

static void test_ztbsv_zero_dimension_quick_return_leaves_x_unchanged(void) {
    TEST_CASE("cblas_ztbsv: zero-dimension quick return leaves x unchanged");
    {
        double_complex a[1] = {zc(NAN, -INFINITY)};
        double_complex x[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex original[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};

        cblas_ztbsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, 0, a, 1, x, 1);
        ASSERT_TRUE(compare_complex_double_array_ieee(x, original, 3, 0.0), "zero-dimension x");
    }
}

static void test_ztbsv_offset_storage_window_reconstructs_rhs(void) {
    TEST_CASE("cblas_ztbsv: offset storage window with stride two reconstructs rhs");
    {
        double_complex a[6] = {zc(0.0, 0.0), zc(2.0, 1.0), zc(1.0, 3.0), zc(4.0, -2.0), zc(-0.75, 2.5), zc(5.0, 0.25)};
        double_complex rhs_storage[7] = {zc(-9.0, 1.0), zc(1.0, 2.0),  zc(8.0, -3.0), zc(-1.0, 0.5),
                                         zc(7.0, 4.0),  zc(0.5, -3.0), zc(6.0, 6.0)};
        double_complex reconstructed[3];

        cblas_ztbsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, &rhs_storage[1], 2);
        apply_tbmv_operator_d('U', 'C', 'N', 3, 1, a, 2, &rhs_storage[1], 2, reconstructed);
        assert_dense_vector_close_d(reconstructed, (double_complex[]){zc(1.0, 2.0), zc(-1.0, 0.5), zc(0.5, -3.0)}, 3,
                                    1.0e-12, "offset reconstruct");
        assert_complex_close_d(rhs_storage[0], zc(-9.0, 1.0), 1.0e-12, "offset guard before");
        assert_complex_close_d(rhs_storage[6], zc(6.0, 6.0), 1.0e-12, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_ztbsv_upper_unit_diagonal_ignores_stored_diagonal();
    test_ztbsv_conj_trans_differs_from_transpose();
    test_ztbsv_lower_negative_stride();
    test_ztbsv_row_major_flips_uplo_and_transpose();
    test_ztbsv_k_equals_zero_solves_diagonal_only_system();
    test_ztbsv_zero_dimension_quick_return_leaves_x_unchanged();
    test_ztbsv_offset_storage_window_reconstructs_rhs();
    print_test_summary("ztbsv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
