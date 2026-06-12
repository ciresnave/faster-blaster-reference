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

static void apply_trmv_operator_f(char uplo, char trans, char diag, int n, const float_complex *a, int lda,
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
                a_val = triangular_dense_entry(a, lda, upper, unit_diag, row, col);
            } else {
                a_val = triangular_dense_entry(a, lda, upper, unit_diag, col, row);
                if (conjugate_transpose) {
                    a_val = conjf(a_val);
                }
            }

            sum += a_val * x[x_start + (col * incx)];
        }

        out_dense[row] = sum;
    }
}

static void test_ctrmv_upper_unit_diagonal_ignores_stored_diagonal(void) {
    TEST_SUITE("CTRMV basic");
    TEST_CASE("cblas_ctrmv: upper unit diagonal ignores stored dense diagonal values");
    {
        float_complex a[9] = {fc(9.0F, 8.0F), fc(0.0F, 0.0F),  fc(0.0F, 0.0F), fc(1.0F, 2.0F), fc(7.0F, -6.0F),
                              fc(0.0F, 0.0F), fc(-0.5F, 1.5F), fc(5.0F, 4.0F), fc(3.0F, -2.0F)};
        float_complex x[3] = {fc(1.0F, -1.0F), fc(2.0F, 0.5F), fc(-0.25F, 3.0F)};
        float_complex original[3];
        float_complex result[3];

        memcpy(original, x, sizeof(x));
        cblas_ctrmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, a, 3, x, 1);
        apply_trmv_operator_f('U', 'N', 'U', 3, a, 3, original, 1, result);
        assert_dense_vector_close_f(x, result, 3, 1.0e-5F, "unit diag result");
    }
}

static void test_ctrmv_conj_trans_differs_from_transpose(void) {
    TEST_CASE("cblas_ctrmv: conjugate transpose differs from transpose");
    {
        float_complex a[9] = {fc(2.0F, 1.0F), fc(0.0F, 0.0F),   fc(0.0F, 0.0F),  fc(1.0F, 3.0F), fc(4.0F, -2.0F),
                              fc(0.0F, 0.0F), fc(-0.75F, 2.5F), fc(5.0F, 0.25F), fc(3.0F, -1.5F)};
        float_complex x_conj[3] = {fc(1.0F, 2.0F), fc(-1.0F, 0.5F), fc(0.5F, -3.0F)};
        float_complex x_trans[3];
        float_complex original[3];
        float_complex expected[3];

        memcpy(x_trans, x_conj, sizeof(x_conj));
        memcpy(original, x_conj, sizeof(x_conj));
        cblas_ctrmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, a, 3, x_conj, 1);
        cblas_ctrmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, a, 3, x_trans, 1);
        apply_trmv_operator_f('U', 'C', 'N', 3, a, 3, original, 1, expected);

        assert_dense_vector_close_f(x_conj, expected, 3, 1.0e-5F, "conj transpose result");
        ASSERT_TRUE(fabsf(crealf(x_conj[0] - x_trans[0])) > 1.0e-4F || fabsf(cimagf(x_conj[0] - x_trans[0])) > 1.0e-4F,
                    "CTRMV conjugate transpose result must differ from plain transpose for complex entries");
    }
}

static void test_ctrmv_lower_negative_stride(void) {
    TEST_CASE("cblas_ctrmv: lower triangular no-transpose supports negative stride");
    {
        float_complex a[9] = {fc(2.0F, 4.0F), fc(1.0F, -2.0F), fc(-1.5F, 0.75F), fc(0.0F, 0.0F), fc(3.0F, 5.0F),
                              fc(6.0F, 8.0F), fc(0.0F, 0.0F),  fc(0.0F, 0.0F),   fc(4.0F, -1.0F)};
        float_complex x[3] = {fc(3.0F, -1.0F), fc(-2.0F, 0.5F), fc(1.0F, 2.0F)};
        float_complex original[3];
        float_complex gathered[3];
        float_complex result[3];

        memcpy(original, x, sizeof(x));
        cblas_ctrmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, a, 3, x, -1);
        apply_trmv_operator_f('L', 'N', 'N', 3, a, 3, original, -1, result);
        gather_vector_f(x, 3, -1, gathered);
        assert_dense_vector_close_f(gathered, result, 3, 1.0e-5F, "lower neg stride result");
    }
}

static void test_ctrmv_row_major_flips_uplo_and_transpose(void) {
    TEST_CASE("cblas_ctrmv: row-major upper/no-trans matches lower/transpose col-major");
    {
        float_complex a_lower[9] = {fc(2.0F, 1.0F), fc(-1.0F, 0.5F), fc(0.75F, 1.25F), fc(0.0F, 0.0F),  fc(3.0F, -2.0F),
                                    fc(4.0F, 0.5F), fc(0.0F, 0.0F),  fc(0.0F, 0.0F),   fc(5.0F, -0.75F)};
        float_complex x_col[3] = {fc(1.0F, -0.5F), fc(-2.0F, 3.0F), fc(0.75F, 1.25F)};
        float_complex x_row[3];

        memcpy(x_row, x_col, sizeof(x_col));
        cblas_ctrmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, a_lower, 3, x_col, 1);
        cblas_ctrmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, a_lower, 3, x_row, 1);
        assert_dense_vector_close_f(x_row, x_col, 3, 1.0e-5F, "row-major flip");
    }
}

static void test_ctrmv_zero_dimension_quick_return_leaves_x_unchanged(void) {
    TEST_CASE("cblas_ctrmv: zero-dimension quick return leaves x unchanged");
    {
        float_complex a[1] = {fc(NAN, -INFINITY)};
        float_complex x[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex original[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};

        cblas_ctrmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, a, 1, x, 1);
        ASSERT_TRUE(compare_complex_float_array_ieee(x, original, 3, 0.0F), "zero-dimension x");
    }
}

static void test_ctrmv_offset_storage_window_matches_expected(void) {
    TEST_CASE("cblas_ctrmv: offset storage window with stride two matches expected result");
    {
        float_complex a[9] = {fc(2.0F, 1.0F), fc(0.0F, 0.0F),   fc(0.0F, 0.0F),  fc(1.0F, 3.0F), fc(4.0F, -2.0F),
                              fc(0.0F, 0.0F), fc(-0.75F, 2.5F), fc(5.0F, 0.25F), fc(3.0F, -1.5F)};
        float_complex x_storage[7] = {fc(-9.0F, 1.0F), fc(1.0F, 2.0F),  fc(8.0F, -3.0F), fc(-1.0F, 0.5F),
                                      fc(7.0F, 4.0F),  fc(0.5F, -3.0F), fc(6.0F, 6.0F)};
        float_complex x_dense[3];
        float_complex actual_dense[3];
        float_complex expected[3];

        gather_vector_f(&x_storage[1], 3, 2, x_dense);
        apply_trmv_operator_f('U', 'C', 'N', 3, a, 3, x_dense, 1, expected);

        cblas_ctrmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, a, 3, &x_storage[1], 2);
        gather_vector_f(&x_storage[1], 3, 2, actual_dense);
        assert_dense_vector_close_f(actual_dense, expected, 3, 1.0e-5F, "offset window");
        assert_complex_close_f(x_storage[0], fc(-9.0F, 1.0F), 1.0e-5F, "offset guard before");
        assert_complex_close_f(x_storage[6], fc(6.0F, 6.0F), 1.0e-5F, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_ctrmv_upper_unit_diagonal_ignores_stored_diagonal();
    test_ctrmv_conj_trans_differs_from_transpose();
    test_ctrmv_lower_negative_stride();
    test_ctrmv_row_major_flips_uplo_and_transpose();
    test_ctrmv_zero_dimension_quick_return_leaves_x_unchanged();
    test_ctrmv_offset_storage_window_matches_expected();
    print_test_summary("ctrmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
