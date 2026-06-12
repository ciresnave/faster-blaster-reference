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

static float_complex triangular_packed_entry(const float_complex *ap, int n, int upper, int unit_diag, int row,
                                             int col) {
    if (row == col) {
        if (unit_diag) {
            return fc(1.0F, 0.0F);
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

    return fc(0.0F, 0.0F);
}

static void assert_complex_close_f(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_vector_close_f(const float_complex *actual, const float_complex *expected, int n, int incx,
                                  float tol, const char *prefix) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s x[%d]", prefix, i);
        assert_complex_close_f(actual[x_start + (i * incx)], expected[x_start + (i * incx)], tol, label);
    }
}

static void gather_vector_f(const float_complex *x, int n, int incx, float_complex *dense) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        dense[i] = x[x_start + (i * incx)];
    }
}

static void scatter_vector_f(const float_complex *dense, int n, int incx, float_complex *x) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        x[x_start + (i * incx)] = dense[i];
    }
}

static void apply_tpmv_expected_f(char uplo, char trans, char diag, int n, const float_complex *ap,
                                  const float_complex *x, int incx, float_complex *expected) {
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int conjugate_transpose = (trans == 'C' || trans == 'c');

    for (int row = 0; row < n; ++row) {
        float_complex sum = fc(0.0F, 0.0F);

        for (int col = 0; col < n; ++col) {
            float_complex a_val;

            if (trans == 'N' || trans == 'n') {
                a_val = triangular_packed_entry(ap, n, upper, unit_diag, row, col);
            } else {
                a_val = triangular_packed_entry(ap, n, upper, unit_diag, col, row);
                if (conjugate_transpose) {
                    a_val = conjf(a_val);
                }
            }

            sum += a_val * x[x_start + (col * incx)];
        }

        expected[x_start + (row * incx)] = sum;
    }
}

static void test_ctpmv_upper_unit_diagonal_ignores_stored_diagonal(void) {
    TEST_SUITE("CTPMV basic");
    TEST_CASE("cblas_ctpmv: unit diagonal ignores stored upper packed diagonal values");
    {
        float_complex ap[6] = {fc(9.0F, 8.0F),  fc(1.0F, 2.0F), fc(7.0F, -6.0F),
                               fc(-0.5F, 1.5F), fc(5.0F, 4.0F), fc(3.0F, -2.0F)};
        float_complex x[3] = {fc(1.0F, -1.0F), fc(2.0F, 0.5F), fc(-0.25F, 3.0F)};
        float_complex expected[3];

        apply_tpmv_expected_f('U', 'N', 'U', 3, ap, x, 1, expected);
        cblas_ctpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, ap, x, 1);
        assert_vector_close_f(x, expected, 3, 1, 1.0e-5F, "unit diag");
    }
}

static void test_ctpmv_conj_trans_differs_from_transpose(void) {
    TEST_CASE("cblas_ctpmv: conjugate transpose conjugates packed off-diagonal entries");
    {
        float_complex ap[6] = {fc(2.0F, 1.0F),   fc(1.0F, 3.0F),  fc(4.0F, -2.0F),
                               fc(-0.75F, 2.5F), fc(5.0F, 0.25F), fc(3.0F, -1.5F)};
        float_complex x[3] = {fc(1.0F, 2.0F), fc(-1.0F, 0.5F), fc(0.5F, -3.0F)};
        float_complex expected[3];
        float_complex transpose_like[3];

        apply_tpmv_expected_f('U', 'C', 'N', 3, ap, x, 1, expected);
        apply_tpmv_expected_f('U', 'T', 'N', 3, ap, x, 1, transpose_like);

        cblas_ctpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, ap, x, 1);
        assert_vector_close_f(x, expected, 3, 1, 1.0e-5F, "conj trans");
        ASSERT_TRUE(fabsf(crealf(expected[0] - transpose_like[0])) > 1.0e-4F ||
                        fabsf(cimagf(expected[0] - transpose_like[0])) > 1.0e-4F,
                    "CTPMV conjugate transpose must differ from plain transpose for complex packed entries");
    }
}

static void test_ctpmv_lower_negative_stride(void) {
    TEST_CASE("cblas_ctpmv: lower packed no-transpose supports negative stride");
    {
        float_complex ap[6] = {fc(2.0F, 4.0F),   fc(1.0F, -2.0F), fc(3.0F, 5.0F),
                               fc(-1.5F, 0.75F), fc(6.0F, 8.0F),  fc(4.0F, -1.0F)};
        float_complex x[3] = {fc(3.0F, -1.0F), fc(-2.0F, 0.5F), fc(1.0F, 2.0F)};
        float_complex expected[3];

        apply_tpmv_expected_f('L', 'N', 'N', 3, ap, x, -1, expected);
        cblas_ctpmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, ap, x, -1);
        assert_vector_close_f(x, expected, 3, -1, 1.0e-5F, "lower neg stride");
    }
}

static void test_ctpmv_row_major_flips_uplo_and_transpose(void) {
    TEST_CASE("cblas_ctpmv: row-major upper/no-trans matches lower/transpose col-major");
    {
        float_complex ap_lower[6] = {fc(2.0F, 1.0F),   fc(-1.0F, 0.5F), fc(3.0F, -2.0F),
                                     fc(0.75F, 1.25F), fc(4.0F, 0.5F),  fc(5.0F, -0.75F)};
        float_complex x_col[3] = {fc(1.0F, -0.5F), fc(-2.0F, 3.0F), fc(0.75F, 1.25F)};
        float_complex x_row[3];

        memcpy(x_row, x_col, sizeof(x_col));
        cblas_ctpmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, ap_lower, x_col, 1);
        cblas_ctpmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, ap_lower, x_row, 1);
        assert_vector_close_f(x_row, x_col, 3, 1, 1.0e-5F, "row-major flip");
    }
}

static void test_ctpmv_zero_dimension_quick_return_leaves_x_unchanged(void) {
    TEST_CASE("cblas_ctpmv: zero-dimension quick return leaves x unchanged");
    {
        float_complex ap[1] = {fc(NAN, -INFINITY)};
        float_complex x[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex original[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};

        cblas_ctpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, ap, x, 1);
        ASSERT_TRUE(compare_complex_float_array_ieee(x, original, 3, 0.0F), "zero-dimension x");
    }
}

static void test_ctpmv_offset_storage_window_matches_expected(void) {
    TEST_CASE("cblas_ctpmv: offset storage window with stride two matches expected result");
    {
        float_complex ap[6] = {fc(2.0F, 1.0F),   fc(1.0F, 3.0F),  fc(4.0F, -2.0F),
                               fc(-0.75F, 2.5F), fc(5.0F, 0.25F), fc(3.0F, -1.5F)};
        float_complex x_storage[7] = {fc(-9.0F, 1.0F), fc(1.0F, 2.0F),  fc(8.0F, -3.0F), fc(-1.0F, 0.5F),
                                      fc(7.0F, 4.0F),  fc(0.5F, -3.0F), fc(6.0F, 6.0F)};
        float_complex x_dense[3];
        float_complex expected[3];
        float_complex expected_storage[7];

        gather_vector_f(&x_storage[1], 3, 2, x_dense);
        apply_tpmv_expected_f('U', 'C', 'N', 3, ap, x_dense, 1, expected);
        memcpy(expected_storage, x_storage, sizeof(x_storage));
        scatter_vector_f(expected, 3, 2, &expected_storage[1]);

        cblas_ctpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_CONJ_TRANS, CBLAS_NON_UNIT, 3, ap, &x_storage[1], 2);
        assert_vector_close_f(&x_storage[1], &expected_storage[1], 3, 2, 1.0e-5F, "offset window");
        assert_complex_close_f(x_storage[0], fc(-9.0F, 1.0F), 1.0e-5F, "offset guard before");
        assert_complex_close_f(x_storage[6], fc(6.0F, 6.0F), 1.0e-5F, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_ctpmv_upper_unit_diagonal_ignores_stored_diagonal();
    test_ctpmv_conj_trans_differs_from_transpose();
    test_ctpmv_lower_negative_stride();
    test_ctpmv_row_major_flips_uplo_and_transpose();
    test_ctpmv_zero_dimension_quick_return_leaves_x_unchanged();
    test_ctpmv_offset_storage_window_matches_expected();
    print_test_summary("ctpmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
