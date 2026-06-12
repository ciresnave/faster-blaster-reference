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

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static float_complex triangular_banded_entry(const float_complex *a, int lda, int k, int upper, int unit_diag, int row,
                                             int col) {
    if (row == col) {
        if (unit_diag) {
            return fc(1.0F, 0.0F);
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

    return fc(0.0F, 0.0F);
}

static void gather_vector_f(const float_complex *x, int n, int incx, float_complex *dense) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        dense[i] = x[x_start + (i * incx)];
    }
}

static void assert_complex_close_f(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_dense_vector_close_f(const float_complex *actual, const float_complex *expected, int n, float tol,
                                        const char *prefix) {
    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, i);
        assert_complex_close_f(actual[i], expected[i], tol, label);
    }
}

static void apply_tbmv_operator_f(char uplo, char trans, char diag, int n, int k, const float_complex *a, int lda,
                                  const float_complex *x, int incx, float_complex *out_dense) {
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int conjugate_transpose = (trans == 'C' || trans == 'c');

    for (int row = 0; row < n; ++row) {
        float_complex sum = fc(0.0F, 0.0F);

        for (int col = 0; col < n; ++col) {
            float_complex a_val;

            if (trans == 'N' || trans == 'n') {
                a_val = triangular_banded_entry(a, lda, k, upper, unit_diag, row, col);
            } else {
                a_val = triangular_banded_entry(a, lda, k, upper, unit_diag, col, row);
                if (conjugate_transpose) {
                    a_val = conjf(a_val);
                }
            }

            sum += a_val * x[x_start + (col * incx)];
        }

        out_dense[row] = sum;
    }
}

static void test_ctbsv_upper_unit_diagonal_ignores_stored_diagonal(void) {
    TEST_SUITE("CTBSV basic");
    TEST_CASE("cblas_ctbsv: upper unit diagonal ignores stored diagonal values");
    {
        float_complex a[6] = {fc(0.0F, 0.0F),  fc(9.0F, 8.0F),  fc(1.0F, 2.0F),
                              fc(7.0F, -6.0F), fc(-0.5F, 1.5F), fc(5.0F, 4.0F)};
        float_complex rhs[3] = {fc(1.0F, -1.0F), fc(2.0F, 0.5F), fc(-0.25F, 3.0F)};
        float_complex reconstructed[3];

        cblas_ctbsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, 1, a, 2, rhs, 1);
        apply_tbmv_operator_f('U', 'N', 'U', 3, 1, a, 2, rhs, 1, reconstructed);
        assert_dense_vector_close_f(reconstructed, (float_complex[]){fc(1.0F, -1.0F), fc(2.0F, 0.5F), fc(-0.25F, 3.0F)},
                                    3, 1.0e-5F, "unit diag reconstruct");
    }
}

static void test_ctbsv_conj_trans_differs_from_transpose(void) {
    TEST_CASE("cblas_ctbsv: conjugate transpose solve differs from transpose");
    {
        float_complex a[6] = {fc(0.0F, 0.0F),  fc(2.0F, 1.0F),   fc(1.0F, 3.0F),
                              fc(4.0F, -2.0F), fc(-0.75F, 2.5F), fc(5.0F, 0.25F)};
        float_complex rhs_conj[3] = {fc(1.0F, 2.0F), fc(-1.0F, 0.5F), fc(0.5F, -3.0F)};
        float_complex rhs_trans[3];
        float_complex reconstructed[3];
        float_complex solved_conj[3];
        float_complex solved_trans[3];

        memcpy(rhs_trans, rhs_conj, sizeof(rhs_conj));
        cblas_ctbsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, rhs_conj, 1);
        cblas_ctbsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, rhs_trans, 1);
        apply_tbmv_operator_f('U', 'C', 'N', 3, 1, a, 2, rhs_conj, 1, reconstructed);
        gather_vector_f(rhs_conj, 3, 1, solved_conj);
        gather_vector_f(rhs_trans, 3, 1, solved_trans);

        assert_dense_vector_close_f(reconstructed, (float_complex[]){fc(1.0F, 2.0F), fc(-1.0F, 0.5F), fc(0.5F, -3.0F)},
                                    3, 1.0e-5F, "conj reconstruct");
        ASSERT_TRUE(fabsf(crealf(solved_conj[0] - solved_trans[0])) > 1.0e-4F ||
                        fabsf(cimagf(solved_conj[0] - solved_trans[0])) > 1.0e-4F,
                    "CTBSV conjugate transpose solution must differ from plain transpose for complex bands");
    }
}

static void test_ctbsv_lower_negative_stride(void) {
    TEST_CASE("cblas_ctbsv: lower-band no-transpose supports negative stride");
    {
        float_complex a[6] = {fc(2.0F, 4.0F),   fc(1.0F, -2.0F), fc(3.0F, 5.0F),
                              fc(-1.5F, 0.75F), fc(6.0F, 8.0F),  fc(0.0F, 0.0F)};
        float_complex rhs[3] = {fc(3.0F, -1.0F), fc(-2.0F, 0.5F), fc(1.0F, 2.0F)};
        float_complex reconstructed[3];

        cblas_ctbsv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, rhs, -1);
        apply_tbmv_operator_f('L', 'N', 'N', 3, 1, a, 2, rhs, -1, reconstructed);
        assert_dense_vector_close_f(reconstructed, (float_complex[]){fc(1.0F, 2.0F), fc(-2.0F, 0.5F), fc(3.0F, -1.0F)},
                                    3, 1.0e-5F, "lower neg stride reconstruct");
    }
}

static void test_ctbsv_row_major_flips_uplo_and_transpose(void) {
    TEST_CASE("cblas_ctbsv: row-major upper/no-trans matches lower/transpose col-major");
    {
        float_complex a_lower[6] = {fc(2.0F, 1.0F),   fc(-1.0F, 0.5F), fc(3.0F, -2.0F),
                                    fc(0.75F, 1.25F), fc(4.0F, 0.5F),  fc(0.0F, 0.0F)};
        float_complex x_col[3] = {fc(1.0F, -0.5F), fc(-2.0F, 3.0F), fc(0.75F, 1.25F)};
        float_complex x_row[3];
        float_complex col_dense[3];
        float_complex row_dense[3];

        memcpy(x_row, x_col, sizeof(x_col));
        cblas_ctbsv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 1, a_lower, 2, x_col, 1);
        cblas_ctbsv(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 1, a_lower, 2, x_row, 1);
        gather_vector_f(x_col, 3, 1, col_dense);
        gather_vector_f(x_row, 3, 1, row_dense);
        assert_dense_vector_close_f(row_dense, col_dense, 3, 1.0e-5F, "row-major flip");
    }
}

static void test_ctbsv_k_equals_zero_solves_diagonal_only_system(void) {
    TEST_CASE("cblas_ctbsv: k = 0 diagonal-only solve reconstructs rhs");
    {
        float_complex a[3] = {fc(2.0F, -1.0F), fc(-3.0F, 0.5F), fc(4.0F, 2.0F)};
        float_complex rhs[3] = {fc(3.0F, 1.0F), fc(6.0F, -2.0F), fc(-2.0F, 0.25F)};
        float_complex reconstructed[3];

        cblas_ctbsv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 0, a, 1, rhs, 1);
        apply_tbmv_operator_f('L', 'N', 'N', 3, 0, a, 1, rhs, 1, reconstructed);
        assert_dense_vector_close_f(reconstructed, (float_complex[]){fc(3.0F, 1.0F), fc(6.0F, -2.0F), fc(-2.0F, 0.25F)},
                                    3, 1.0e-5F, "k=0 diagonal reconstruct");
    }
}

static void test_ctbsv_zero_dimension_quick_return_leaves_x_unchanged(void) {
    TEST_CASE("cblas_ctbsv: zero-dimension quick return leaves x unchanged");
    {
        float_complex a[1] = {fc(NAN, -INFINITY)};
        float_complex x[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex original[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};

        cblas_ctbsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, 0, a, 1, x, 1);
        ASSERT_TRUE(compare_complex_float_array_ieee(x, original, 3, 0.0F), "zero-dimension x");
    }
}

static void test_ctbsv_offset_storage_window_reconstructs_rhs(void) {
    TEST_CASE("cblas_ctbsv: offset storage window with stride two reconstructs rhs");
    {
        float_complex a[6] = {fc(0.0F, 0.0F),  fc(2.0F, 1.0F),   fc(1.0F, 3.0F),
                              fc(4.0F, -2.0F), fc(-0.75F, 2.5F), fc(5.0F, 0.25F)};
        float_complex rhs_storage[7] = {fc(-9.0F, 1.0F), fc(1.0F, 2.0F),  fc(8.0F, -3.0F), fc(-1.0F, 0.5F),
                                        fc(7.0F, 4.0F),  fc(0.5F, -3.0F), fc(6.0F, 6.0F)};
        float_complex reconstructed[3];

        cblas_ctbsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, &rhs_storage[1], 2);
        apply_tbmv_operator_f('U', 'C', 'N', 3, 1, a, 2, &rhs_storage[1], 2, reconstructed);
        assert_dense_vector_close_f(reconstructed, (float_complex[]){fc(1.0F, 2.0F), fc(-1.0F, 0.5F), fc(0.5F, -3.0F)},
                                    3, 1.0e-5F, "offset reconstruct");
        assert_complex_close_f(rhs_storage[0], fc(-9.0F, 1.0F), 1.0e-5F, "offset guard before");
        assert_complex_close_f(rhs_storage[6], fc(6.0F, 6.0F), 1.0e-5F, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_ctbsv_upper_unit_diagonal_ignores_stored_diagonal();
    test_ctbsv_conj_trans_differs_from_transpose();
    test_ctbsv_lower_negative_stride();
    test_ctbsv_row_major_flips_uplo_and_transpose();
    test_ctbsv_k_equals_zero_solves_diagonal_only_system();
    test_ctbsv_zero_dimension_quick_return_leaves_x_unchanged();
    test_ctbsv_offset_storage_window_reconstructs_rhs();
    print_test_summary("ctbsv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
