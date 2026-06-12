#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum {
    CBLAS_ROW_MAJOR = 101,
    CBLAS_COL_MAJOR = 102,
    CBLAS_NO_TRANS = 111,
    CBLAS_TRANS = 112,
    CBLAS_UPPER = 121,
    CBLAS_LOWER = 122,
    CBLAS_NON_UNIT = 131,
    CBLAS_UNIT = 132
};

static double triangular_banded_entry_d(const double *a, int lda, int k, int upper, int unit_diag, int row, int col) {
    int column_offset = col * lda;

    if (row == col) {
        if (unit_diag) {
            return 1.0;
        }

        return upper ? a[k + column_offset] : a[column_offset];
    }

    if (upper) {
        if (row < col && (col - row) <= k) {
            return a[(k + row - col) + column_offset];
        }
    } else {
        if (row > col && (row - col) <= k) {
            return a[(row - col) + column_offset];
        }
    }

    return 0.0;
}

static void gather_vector_d(const double *x, int n, int incx, double *dense) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        dense[i] = x[x_start + (i * incx)];
    }
}

static void scatter_vector_d(const double *dense, int n, int incx, double *x) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        x[x_start + (i * incx)] = dense[i];
    }
}

static void assert_dense_vector_close_d(const double *actual, const double *expected, int n, double tol,
                                        const char *prefix) {
    for (int i = 0; i < n; ++i) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, i);
        ASSERT_EQ_DBL(actual[i], expected[i], tol, label);
    }
}

static void apply_tbmv_operator_d(char uplo, char trans, char diag, int n, int k, const double *a, int lda,
                                  const double *x, int incx, double *out_dense) {
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int row = 0; row < n; ++row) {
        double sum = 0.0;

        for (int col = 0; col < n; ++col) {
            double a_val;

            if (trans == 'N' || trans == 'n') {
                a_val = triangular_banded_entry_d(a, lda, k, upper, unit_diag, row, col);
            } else {
                int source_row = col;
                int source_col = row;

                a_val = triangular_banded_entry_d(a, lda, k, upper, unit_diag, source_row, source_col);
            }

            sum += a_val * x[x_start + (col * incx)];
        }

        out_dense[row] = sum;
    }
}

static void test_dtbsv_upper_unit_diagonal_ignores_stored_diagonal(void) {
    TEST_SUITE("DTBSV basic");
    TEST_CASE("cblas_dtbsv: upper unit diagonal ignores stored diagonal values");
    {
        double a[6] = {0.0, 9.0, 1.0, 7.0, -0.5, 5.0};
        double rhs[3] = {1.0, 2.0, -0.25};
        double reconstructed[3];

        cblas_dtbsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, 1, a, 2, rhs, 1);
        apply_tbmv_operator_d('U', 'N', 'U', 3, 1, a, 2, rhs, 1, reconstructed);
        assert_dense_vector_close_d(reconstructed, (double[]){1.0, 2.0, -0.25}, 3, 1.0e-12, "unit diag reconstruct");
    }
}

static void test_dtbsv_upper_transpose_matches_expected(void) {
    TEST_CASE("cblas_dtbsv: upper transpose solve reconstructs original rhs");
    {
        double a[6] = {0.0, 2.0, 1.0, 4.0, -0.75, 5.0};
        double rhs[3] = {1.0, -1.0, 0.5};
        double reconstructed[3];

        cblas_dtbsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, rhs, 1);
        apply_tbmv_operator_d('U', 'T', 'N', 3, 1, a, 2, rhs, 1, reconstructed);
        assert_dense_vector_close_d(reconstructed, (double[]){1.0, -1.0, 0.5}, 3, 1.0e-12,
                                    "upper transpose reconstruct");
    }
}

static void test_dtbsv_lower_negative_stride(void) {
    TEST_CASE("cblas_dtbsv: lower-band no-transpose supports negative stride");
    {
        double a[6] = {2.0, 1.0, 3.0, -1.5, 6.0, 0.0};
        double dense_rhs[3] = {1.0, -2.0, 3.0};
        double x_storage[3] = {0.0, 0.0, 0.0};
        double solved[3];
        double reconstructed[3];

        scatter_vector_d(dense_rhs, 3, -1, x_storage);
        cblas_dtbsv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, x_storage, -1);
        gather_vector_d(x_storage, 3, -1, solved);
        apply_tbmv_operator_d('L', 'N', 'N', 3, 1, a, 2, solved, 1, reconstructed);
        assert_dense_vector_close_d(reconstructed, dense_rhs, 3, 1.0e-12, "lower neg stride reconstruct");
    }
}

static void test_dtbsv_row_major_flips_uplo_and_transpose(void) {
    TEST_CASE("cblas_dtbsv: row-major upper/no-trans matches lower/transpose col-major");
    {
        double a_lower[6] = {2.0, -1.0, 3.0, 0.75, 4.0, 0.0};
        double rhs_col[3] = {1.0, -2.0, 0.75};
        double rhs_row[3];
        double col_dense[3];
        double row_dense[3];

        memcpy(rhs_row, rhs_col, sizeof(rhs_col));
        cblas_dtbsv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 1, a_lower, 2, rhs_col, 1);
        cblas_dtbsv(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 1, a_lower, 2, rhs_row, 1);
        gather_vector_d(rhs_col, 3, 1, col_dense);
        gather_vector_d(rhs_row, 3, 1, row_dense);
        assert_dense_vector_close_d(row_dense, col_dense, 3, 1.0e-12, "row-major flip");
    }
}

static void test_dtbsv_k_equals_zero_solves_diagonal_only_system(void) {
    TEST_CASE("cblas_dtbsv: k = 0 diagonal-only solve reconstructs rhs");
    {
        double a[3] = {2.0, -3.0, 4.0};
        double rhs[3] = {3.0, 6.0, -2.0};
        double reconstructed[3];

        cblas_dtbsv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 0, a, 1, rhs, 1);
        apply_tbmv_operator_d('L', 'N', 'N', 3, 0, a, 1, rhs, 1, reconstructed);
        assert_dense_vector_close_d(reconstructed, (double[]){3.0, 6.0, -2.0}, 3, 1.0e-12, "k=0 diagonal reconstruct");
    }
}

static void test_dtbsv_zero_dimension_quick_return_leaves_x_unchanged(void) {
    TEST_CASE("cblas_dtbsv: zero-dimension quick return leaves x unchanged");
    {
        double a[1] = {INFINITY};
        double x[3] = {NAN, -0.0, DBL_TRUE_MIN};
        double original[3] = {NAN, -0.0, DBL_TRUE_MIN};

        cblas_dtbsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, 0, a, 1, x, 1);
        ASSERT_TRUE(compare_double_array_ieee(x, original, 3, 0.0), "zero-dimension x");
    }
}

int main(void) {
    srand(42);
    test_dtbsv_upper_unit_diagonal_ignores_stored_diagonal();
    test_dtbsv_upper_transpose_matches_expected();
    test_dtbsv_lower_negative_stride();
    test_dtbsv_row_major_flips_uplo_and_transpose();
    test_dtbsv_k_equals_zero_solves_diagonal_only_system();
    test_dtbsv_zero_dimension_quick_return_leaves_x_unchanged();
    print_test_summary("dtbsv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

