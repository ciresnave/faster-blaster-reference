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

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static float_complex triangular_dense_entry(const float_complex *a, int lda, int upper, int unit_diag, int row,
                                            int col) {
    if (row == col) {
        return unit_diag ? fc(1.0F, 0.0F) : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : fc(0.0F, 0.0F);
    }

    return (row > col) ? a[row + (col * lda)] : fc(0.0F, 0.0F);
}

static void assert_complex_close_f(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_matrix_close_f(const float_complex *actual, const float_complex *expected, int m, int n, int lda,
                                  float tol, const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_f(actual[row + (col * lda)], expected[row + (col * m)], tol, label);
        }
    }
}

static void apply_trmm_expected_f(char side, char uplo, char transa, char diag, int m, int n, float_complex alpha,
                                  const float_complex *a, int lda, const float_complex *b, int ldb,
                                  float_complex *out) {
    int left = (side == 'L' || side == 'l');
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');
    int conjugate_transpose = (transa == 'C' || transa == 'c');

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            float_complex sum = fc(0.0F, 0.0F);

            if (left) {
                for (int k = 0; k < m; ++k) {
                    float_complex a_val;

                    if (transa == 'N' || transa == 'n') {
                        a_val = triangular_dense_entry(a, lda, upper, unit_diag, row, k);
                    } else {
                        a_val = triangular_dense_entry(a, lda, upper, unit_diag, k, row);
                        if (conjugate_transpose) {
                            a_val = conjf(a_val);
                        }
                    }

                    sum += a_val * b[k + (col * ldb)];
                }
            } else {
                for (int k = 0; k < n; ++k) {
                    float_complex a_val;

                    if (transa == 'N' || transa == 'n') {
                        a_val = triangular_dense_entry(a, lda, upper, unit_diag, k, col);
                    } else {
                        a_val = triangular_dense_entry(a, lda, upper, unit_diag, col, k);
                        if (conjugate_transpose) {
                            a_val = conjf(a_val);
                        }
                    }

                    sum += b[row + (k * ldb)] * a_val;
                }
            }

            out[row + (col * m)] = alpha * sum;
        }
    }
}

static void test_ctrmm_alpha_zero_zeros_output(void) {
    TEST_SUITE("CTRMM basic");
    TEST_CASE("cblas_ctrmm: alpha zero clears the output matrix without requiring A");
    {
        float_complex b[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(-INFINITY, NAN),
                              fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex expected[4] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F)};

        cblas_ctrmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 2, 2, fc(0.0F, 0.0F),
                    NULL, 0, b, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(b, expected, 4, 0.0F), "alpha zero");
    }
}

static void test_ctrmm_left_upper_unit_diagonal(void) {
    TEST_CASE("cblas_ctrmm: left upper unit diagonal ignores stored diagonal values");
    {
        float_complex a[9] = {fc(9.0F, 8.0F), fc(0.0F, 0.0F),  fc(0.0F, 0.0F), fc(1.0F, 2.0F), fc(7.0F, -6.0F),
                              fc(0.0F, 0.0F), fc(-0.5F, 1.5F), fc(5.0F, 4.0F), fc(3.0F, -2.0F)};
        float_complex b[6] = {fc(1.0F, -1.0F), fc(2.0F, 0.5F),  fc(-0.25F, 3.0F),
                              fc(0.5F, 1.0F),  fc(-1.0F, 2.0F), fc(3.0F, -0.5F)};
        float_complex original[6];
        float_complex expected[6];

        memcpy(original, b, sizeof(b));
        cblas_ctrmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, 2, fc(1.0F, 0.0F), a, 3, b,
                    3);
        apply_trmm_expected_f('L', 'U', 'N', 'U', 3, 2, fc(1.0F, 0.0F), a, 3, original, 3, expected);
        assert_matrix_close_f(b, expected, 3, 2, 3, 1.0e-5F, "left unit diag");
    }
}

static void test_ctrmm_conj_trans_differs_from_transpose(void) {
    TEST_CASE("cblas_ctrmm: conjugate transpose differs from transpose");
    {
        float_complex a[9] = {fc(2.0F, 1.0F), fc(0.0F, 0.0F),   fc(0.0F, 0.0F),  fc(1.0F, 3.0F), fc(4.0F, -2.0F),
                              fc(0.0F, 0.0F), fc(-0.75F, 2.5F), fc(5.0F, 0.25F), fc(3.0F, -1.5F)};
        float_complex b_conj[6] = {fc(1.0F, 2.0F),  fc(-1.0F, 0.5F), fc(0.5F, -3.0F),
                                   fc(2.0F, -1.0F), fc(1.5F, 0.25F), fc(-0.5F, 1.0F)};
        float_complex b_trans[6];
        float_complex original[6];
        float_complex expected[6];

        memcpy(b_trans, b_conj, sizeof(b_conj));
        memcpy(original, b_conj, sizeof(b_conj));
        cblas_ctrmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, 2, fc(1.0F, 0.0F), a,
                    3, b_conj, 3);
        cblas_ctrmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 2, fc(1.0F, 0.0F), a, 3,
                    b_trans, 3);
        apply_trmm_expected_f('L', 'U', 'C', 'N', 3, 2, fc(1.0F, 0.0F), a, 3, original, 3, expected);

        assert_matrix_close_f(b_conj, expected, 3, 2, 3, 1.0e-5F, "conj transpose");
        ASSERT_TRUE(fabsf(crealf(b_conj[0] - b_trans[0])) > 1.0e-4F || fabsf(cimagf(b_conj[0] - b_trans[0])) > 1.0e-4F,
                    "CTRMM conjugate transpose result must differ from plain transpose for complex entries");
    }
}

static void test_ctrmm_right_lower_nonunit(void) {
    TEST_CASE("cblas_ctrmm: right lower no-transpose matches explicit triangular multiply");
    {
        float_complex a[4] = {fc(2.0F, 4.0F), fc(1.0F, -2.0F), fc(0.0F, 0.0F), fc(3.0F, 5.0F)};
        float_complex b[6] = {fc(3.0F, -1.0F),  fc(-2.0F, 0.5F), fc(1.0F, 2.0F),
                              fc(0.25F, -1.5F), fc(2.5F, 1.0F),  fc(-0.75F, 0.5F)};
        float_complex original[6];
        float_complex expected[6];

        memcpy(original, b, sizeof(b));
        cblas_ctrmm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 2, fc(0.5F, -0.25F),
                    a, 2, b, 3);
        apply_trmm_expected_f('R', 'L', 'N', 'N', 3, 2, fc(0.5F, -0.25F), a, 2, original, 3, expected);
        assert_matrix_close_f(b, expected, 3, 2, 3, 1.0e-5F, "right lower");
    }
}

static void test_ctrmm_row_major_flips_side_uplo_and_transpose(void) {
    TEST_CASE("cblas_ctrmm: row-major left/upper/no-trans matches col-major right/lower/transpose for square matrices");
    {
        float_complex a[4] = {fc(2.0F, 1.0F), fc(-1.0F, 0.5F), fc(0.0F, 0.0F), fc(3.0F, -2.0F)};
        float_complex b_col[4] = {fc(1.0F, -0.5F), fc(-2.0F, 3.0F), fc(0.75F, 1.25F), fc(-1.5F, 0.25F)};
        float_complex b_row[4];

        memcpy(b_row, b_col, sizeof(b_col));
        cblas_ctrmm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 2, 2, fc(1.0F, 0.0F), a, 2,
                    b_col, 2);
        cblas_ctrmm(CBLAS_ROW_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 2, 2, fc(1.0F, 0.0F), a,
                    2, b_row, 2);
        assert_matrix_close_f(b_row, b_col, 2, 2, 2, 1.0e-5F, "row-major flip");
    }
}

static void test_ctrmm_zero_dimension_quick_return_leaves_b_unchanged(void) {
    TEST_CASE("cblas_ctrmm: zero dimension quick return leaves B unchanged");
    {
        float_complex a[4] = {fc(7.0F, 2.0F), fc(0.0F, 0.0F), fc(-1.0F, 0.5F), fc(3.0F, -4.0F)};
        float_complex b[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(-INFINITY, NAN),
                              fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex original[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(-INFINITY, NAN),
                                     fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};

        cblas_ctrmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, 2, fc(1.5F, -0.25F), a,
                    2, b, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(b, original, 4, 0.0F), "zero dimension");
    }
}

static void test_ctrmm_invalid_ldb_leaves_b_unchanged(void) {
    TEST_CASE("cblas_ctrmm: invalid ldb leaves B unchanged");
    {
        float_complex a[4] = {fc(7.0F, 2.0F), fc(0.0F, 0.0F), fc(-1.0F, 0.5F), fc(3.0F, -4.0F)};
        float_complex b[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(-INFINITY, NAN),
                              fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex original[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(-INFINITY, NAN),
                                     fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};

        cblas_ctrmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 2, 2, fc(1.5F, -0.25F), a,
                    2, b, 0);
        ASSERT_TRUE(compare_complex_float_array_ieee(b, original, 4, 0.0F), "invalid ldb");
    }
}

static void test_ctrmm_offset_submatrices_match_expected(void) {
    TEST_CASE("cblas_ctrmm: offset submatrices with non-unit leading dimensions match expected");
    {
        int m = 2;
        int n = 2;
        int lda = 4;
        int ldb = 4;
        float_complex a_storage[10] = {fc(50.0F, 0.0F), fc(2.0F, 1.0F),  fc(51.0F, 0.0F), fc(52.0F, 0.0F),
                                       fc(53.0F, 0.0F), fc(-1.0F, 0.5F), fc(3.0F, -2.0F), fc(54.0F, 0.0F),
                                       fc(55.0F, 0.0F), fc(56.0F, 0.0F)};
        float_complex b_storage[10] = {fc(60.0F, 0.0F), fc(1.0F, -0.5F),  fc(-2.0F, 3.0F),  fc(61.0F, 0.0F),
                                       fc(62.0F, 0.0F), fc(0.75F, 1.25F), fc(-1.5F, 0.25F), fc(63.0F, 0.0F),
                                       fc(64.0F, 0.0F), fc(65.0F, 0.0F)};
        float_complex a_expected[10];
        float_complex b_expected[10];
        float_complex original_storage[10];
        float_complex expected[4];

        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        memcpy(original_storage, b_storage, sizeof(b_storage));
        apply_trmm_expected_f('L', 'U', 'N', 'N', m, n, fc(1.25F, -0.5F), &a_storage[1], lda, &original_storage[1], ldb,
                              expected);
        b_expected[1] = expected[0];
        b_expected[2] = expected[1];
        b_expected[5] = expected[2];
        b_expected[6] = expected[3];

        cblas_ctrmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, m, n, fc(1.25F, -0.5F),
                    &a_storage[1], lda, &b_storage[1], ldb);

        ASSERT_TRUE(compare_complex_float_array_ieee(a_storage, a_expected, 10, 0.0F),
                    "offset submatrix A storage preserved");
        ASSERT_TRUE(compare_complex_float_array_ieee(b_storage, b_expected, 10, 1.0e-5F),
                    "offset submatrix B storage matches expected");
    }
}

int main(void) {
    srand(42);
    test_ctrmm_alpha_zero_zeros_output();
    test_ctrmm_left_upper_unit_diagonal();
    test_ctrmm_conj_trans_differs_from_transpose();
    test_ctrmm_right_lower_nonunit();
    test_ctrmm_row_major_flips_side_uplo_and_transpose();
    test_ctrmm_zero_dimension_quick_return_leaves_b_unchanged();
    test_ctrmm_invalid_ldb_leaves_b_unchanged();
    test_ctrmm_offset_submatrices_match_expected();
    print_test_summary("ctrmm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
