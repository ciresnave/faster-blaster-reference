/* Stronger coverage for zgemm_batch */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static int matrix_index(int ld, int row, int col) {
    return row + (col * ld);
}

static double_complex conjugate_z(double_complex value) {
    return zc(creal(value), -cimag(value));
}

static double_complex gemm_entry_z(const double_complex *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[matrix_index(ld, row, col)];
    }

    if (trans == 'T' || trans == 't') {
        return matrix[col + (row * ld)];
    }

    return conjugate_z(matrix[col + (row * ld)]);
}

static void expected_gemm_batch_z(char trans_a, char trans_b, int m, int n, int k, double_complex alpha,
                                  const double_complex *a, int lda, const double_complex *b, int ldb,
                                  double_complex beta, const double_complex *c_in, int ldc, double_complex *expected) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            double_complex sum = zc(0.0, 0.0);

            for (int index = 0; index < k; ++index) {
                sum += gemm_entry_z(a, lda, trans_a, row, index) * gemm_entry_z(b, ldb, trans_b, index, col);
            }

            expected[matrix_index(ldc, row, col)] = (alpha * sum) + (beta * c_in[matrix_index(ldc, row, col)]);
        }
    }
}

static void assert_complex_close_z(double_complex actual, double_complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void assert_matrix_close_z(const double_complex *actual, const double_complex *expected, int ldc, int m, int n,
                                  double tol, const char *prefix) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_z(actual[matrix_index(ldc, row, col)], expected[matrix_index(ldc, row, col)], tol,
                                   label);
        }
    }
}

static void assert_buffer_unchanged_z(const double_complex *actual, const double_complex *expected, int length,
                                      double tol, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        assert_complex_close_z(actual[index], expected[index], tol, label);
    }
}

static void test_zgemm_batch_count_zero_quick_return(void) {
    TEST_SUITE("ZGEMM_BATCH basic");
    TEST_CASE("zgemm_batch: batch_count=0 quick return leaves output unchanged");
    {
        double_complex a[4] = {zc(1.0, 0.5), zc(-2.0, 1.0), zc(0.5, -1.5), zc(3.0, 0.25)};
        double_complex b[4] = {zc(0.25, -0.5), zc(1.0, 1.25), zc(-1.5, 0.75), zc(2.0, -0.25)};
        double_complex c[8] = {zc(0.5, -1.0), zc(1.5, 0.25),  zc(2.0, -0.5), zc(-0.25, 0.75),
                               zc(-1.5, 0.5), zc(0.25, -2.0), zc(1.0, 0.75), zc(-0.5, -1.25)};
        double_complex expected[8];

        memcpy(expected, c, sizeof(c));
        zgemm_batch('N', 'N', 2, 2, 2, zc(1.25, -0.5), a, 2, b, 2, zc(-0.5, 0.25), c, 2, 0);
        assert_buffer_unchanged_z(c, expected, 8, 1.0e-12, "batch_count zero");
    }
}

static void test_zgemm_batch_alpha_zero_scales_c_without_input_batches(void) {
    TEST_CASE("zgemm_batch: alpha zero scales each batch without requiring A or B");
    {
        double_complex c[8] = {zc(0.5, -1.0), zc(1.5, 0.25),  zc(2.0, -0.5), zc(-0.25, 0.75),
                               zc(-1.5, 0.5), zc(0.25, -2.0), zc(1.0, 0.75), zc(-0.5, -1.25)};
        double_complex expected[8];

        memcpy(expected, c, sizeof(c));
        for (int index = 0; index < 8; ++index) {
            expected[index] = zc(-0.5, 0.25) * expected[index];
        }

        zgemm_batch('N', 'N', 2, 2, 3, zc(0.0, 0.0), NULL, 2, NULL, 3, zc(-0.5, 0.25), c, 2, 2);
        assert_buffer_unchanged_z(c, expected, 8, 1.0e-12, "alpha zero null inputs");
    }
}

static void test_zgemm_batch_k_zero_scales_c_without_input_batches(void) {
    TEST_CASE("zgemm_batch: k=0 scales each batch without requiring A or B");
    {
        double_complex c[12] = {zc(0.5, -1.0),   zc(1.5, 0.25), zc(NAN, NAN),    zc(2.0, -0.5),
                                zc(-0.25, 0.75), zc(NAN, NAN),  zc(-1.5, 0.5),   zc(0.25, -2.0),
                                zc(NAN, NAN),    zc(1.0, 0.75), zc(-0.5, -1.25), zc(NAN, NAN)};
        double_complex expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_z('N', 'N', 2, 2, 0, zc(1.25, -0.5), NULL, 0, NULL, 0, zc(-0.5, 0.25), c, 3, expected);
        expected_gemm_batch_z('N', 'N', 2, 2, 0, zc(1.25, -0.5), NULL, 0, NULL, 0, zc(-0.5, 0.25), c + 6, 3,
                              expected + 6);

        zgemm_batch('N', 'N', 2, 2, 0, zc(1.25, -0.5), NULL, 0, NULL, 0, zc(-0.5, 0.25), c, 3, 2);

        assert_matrix_close_z(c, expected, 3, 2, 2, 1.0e-12, "k zero batch0");
        assert_matrix_close_z(c + 6, expected + 6, 3, 2, 2, 1.0e-12, "k zero batch1");
        ASSERT_TRUE(isnan(creal(c[2])) && isnan(cimag(c[2])), "k zero batch0 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(creal(c[5])) && isnan(cimag(c[5])), "k zero batch0 guard row 2 col 1 remains NAN");
        ASSERT_TRUE(isnan(creal(c[8])) && isnan(cimag(c[8])), "k zero batch1 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(creal(c[11])) && isnan(cimag(c[11])), "k zero batch1 guard row 2 col 1 remains NAN");
    }
}

static void test_zgemm_batch_padded_batches_match_formula(void) {
    TEST_CASE("zgemm_batch: padded batches match explicit formula and preserve NAN guards");
    {
        double_complex a[12] = {zc(1.0, 0.5),  zc(-2.0, 1.0), zc(NAN, NAN),    zc(0.5, -1.5),
                                zc(3.0, 0.25), zc(NAN, NAN),  zc(2.0, -0.5),   zc(1.5, 0.75),
                                zc(NAN, NAN),  zc(-1.0, 2.0), zc(0.25, -1.25), zc(NAN, NAN)};
        double_complex b[12] = {zc(0.25, -0.5), zc(1.0, 1.25),  zc(NAN, NAN),  zc(-1.5, 0.75),
                                zc(2.0, -0.25), zc(NAN, NAN),   zc(-2.0, 0.5), zc(0.75, -1.0),
                                zc(NAN, NAN),   zc(1.25, 0.25), zc(-0.5, 1.5), zc(NAN, NAN)};
        double_complex c[12] = {zc(0.5, -1.0),   zc(1.5, 0.25), zc(NAN, NAN),    zc(2.0, -0.5),
                                zc(-0.25, 0.75), zc(NAN, NAN),  zc(-1.5, 0.5),   zc(0.25, -2.0),
                                zc(NAN, NAN),    zc(1.0, 0.75), zc(-0.5, -1.25), zc(NAN, NAN)};
        double_complex expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_z('N', 'N', 2, 2, 2, zc(0.75, -0.25), a, 3, b, 3, zc(-0.5, 0.25), c, 3, expected);
        expected_gemm_batch_z('N', 'N', 2, 2, 2, zc(0.75, -0.25), a + 6, 3, b + 6, 3, zc(-0.5, 0.25), c + 6, 3,
                              expected + 6);

        zgemm_batch('N', 'N', 2, 2, 2, zc(0.75, -0.25), a, 3, b, 3, zc(-0.5, 0.25), c, 3, 2);

        assert_matrix_close_z(c, expected, 3, 2, 2, 1.0e-12, "padded batch0");
        assert_matrix_close_z(c + 6, expected + 6, 3, 2, 2, 1.0e-12, "padded batch1");
        ASSERT_TRUE(isnan(creal(c[2])) && isnan(cimag(c[2])), "batch0 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(creal(c[5])) && isnan(cimag(c[5])), "batch0 guard row 2 col 1 remains NAN");
        ASSERT_TRUE(isnan(creal(c[8])) && isnan(cimag(c[8])), "batch1 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(creal(c[11])) && isnan(cimag(c[11])), "batch1 guard row 2 col 1 remains NAN");
    }
}

static void test_zgemm_batch_conjugate_transpose_matches_formula(void) {
    TEST_CASE("zgemm_batch: conjugate-transpose batches match explicit formula");
    {
        double_complex a[8] = {zc(1.0, 2.0),   zc(-2.0, 0.5),  zc(0.5, -1.5), zc(3.0, 0.25),
                               zc(-1.0, 1.25), zc(2.0, -0.75), zc(0.75, 1.5), zc(-0.5, -2.0)};
        double_complex b[8] = {zc(0.25, -1.5), zc(2.0, 0.5),   zc(1.0, -0.25), zc(-0.5, 1.0),
                               zc(-2.0, 0.75), zc(1.25, -0.5), zc(1.5, 0.25),  zc(0.5, -1.5)};
        double_complex c[8] = {zc(0.5, -1.0), zc(1.5, 0.25),  zc(2.0, -0.5), zc(-0.25, 0.75),
                               zc(-1.5, 0.5), zc(0.25, -2.0), zc(1.0, 0.75), zc(-0.5, -1.25)};
        double_complex expected[8];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_z('C', 'N', 2, 2, 2, zc(1.25, -0.5), a, 2, b, 2, zc(-0.25, 0.5), c, 2, expected);
        expected_gemm_batch_z('C', 'N', 2, 2, 2, zc(1.25, -0.5), a + 4, 2, b + 4, 2, zc(-0.25, 0.5), c + 4, 2,
                              expected + 4);

        zgemm_batch('C', 'N', 2, 2, 2, zc(1.25, -0.5), a, 2, b, 2, zc(-0.25, 0.5), c, 2, 2);

        assert_matrix_close_z(c, expected, 2, 2, 2, 1.0e-12, "conjugate batch0");
        assert_matrix_close_z(c + 4, expected + 4, 2, 2, 2, 1.0e-12, "conjugate batch1");
    }
}

int main(void) {
    srand(42);
    test_zgemm_batch_count_zero_quick_return();
    test_zgemm_batch_alpha_zero_scales_c_without_input_batches();
    test_zgemm_batch_k_zero_scales_c_without_input_batches();
    test_zgemm_batch_padded_batches_match_formula();
    test_zgemm_batch_conjugate_transpose_matches_formula();
    print_test_summary("zgemm_batch");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
