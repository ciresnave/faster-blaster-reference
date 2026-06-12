/* Stronger coverage for zgemm3m_batch_strided */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

void zgemm3m_batch_strided(char transa, char transb, int m, int n, int k, double_complex alpha, const double_complex *a,
                           int lda, long long stridea, const double_complex *b, int ldb, long long strideb,
                           double_complex beta, double_complex *c, int ldc, long long stridec, int batch_count);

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

static void test_zgemm3m_batch_strided_batch_count_zero_quick_return(void) {
    TEST_SUITE("ZGEMM3M_BATCH_STRIDED basic");
    TEST_CASE("zgemm3m_batch_strided: batch_count=0 quick return leaves output unchanged");
    {
        double_complex a[4] = {zc(NAN, -INFINITY), zc(INFINITY, NAN), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                               zc(-INFINITY, 0.0)};
        double_complex b[4] = {zc(-INFINITY, NAN), zc(NAN, -0.0), zc(INFINITY, -INFINITY),
                               zc(-DBL_TRUE_MIN, DBL_TRUE_MIN)};
        double_complex c[8] = {zc(NAN, -0.0),      zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                               zc(-INFINITY, NAN), zc(0.0, -0.0),           zc(-0.0, 0.0),
                               zc(INFINITY, NAN),  zc(NAN, INFINITY)};
        double_complex expected[8] = {zc(NAN, -0.0),      zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                                      zc(-INFINITY, NAN), zc(0.0, -0.0),           zc(-0.0, 0.0),
                                      zc(INFINITY, NAN),  zc(NAN, INFINITY)};

        zgemm3m_batch_strided('N', 'N', 2, 2, 2, zc(1.25, -0.5), a, 2, 4LL, b, 2, 4LL, zc(-0.5, 0.25), c, 2, 4LL, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 8, 0.0), "batch_count zero");
    }
}

static void test_zgemm3m_batch_strided_alpha_zero_scales_c_without_input_batches(void) {
    TEST_CASE("zgemm3m_batch_strided: alpha zero scales each batch without requiring A or B");
    {
        double_complex c[8] = {zc(NAN, -0.0),      zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                               zc(-INFINITY, NAN), zc(0.0, -0.0),           zc(-0.0, 0.0),
                               zc(INFINITY, NAN),  zc(NAN, INFINITY)};
        double_complex expected[8];

        memcpy(expected, c, sizeof(c));
        for (int index = 0; index < 8; ++index) {
            expected[index] = zc(-0.5, 0.25) * expected[index];
        }

        zgemm3m_batch_strided('N', 'N', 2, 2, 3, zc(0.0, 0.0), NULL, 2, 0LL, NULL, 3, 0LL, zc(-0.5, 0.25), c, 2, 4LL,
                              2);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 8, 0.0), "alpha zero null inputs");
    }
}

static void test_zgemm3m_batch_strided_k_zero_scales_c_without_input_batches(void) {
    TEST_CASE("zgemm3m_batch_strided: k=0 scales each batch without requiring A or B");
    {
        double_complex c[12] = {zc(0.5, -1.0), zc(1.5, 0.25),   zc(2.0, -0.5), zc(-0.25, 0.75),
                                zc(NAN, NAN),  zc(NAN, NAN),    zc(-1.5, 0.5), zc(0.25, -2.0),
                                zc(1.0, 0.75), zc(-0.5, -1.25), zc(NAN, NAN),  zc(NAN, NAN)};
        double_complex expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_z('N', 'N', 2, 2, 0, zc(1.25, -0.5), NULL, 0, NULL, 0, zc(-0.5, 0.25), c, 2, expected);
        expected_gemm_batch_z('N', 'N', 2, 2, 0, zc(1.25, -0.5), NULL, 0, NULL, 0, zc(-0.5, 0.25), c + 6, 2,
                              expected + 6);

        zgemm3m_batch_strided('N', 'N', 2, 2, 0, zc(1.25, -0.5), NULL, 0, 0LL, NULL, 0, 0LL, zc(-0.5, 0.25), c, 2, 6LL,
                              2);

        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 12, 0.0), "k zero full buffer");
    }
}

static void test_zgemm3m_batch_strided_non_unit_stride_matches_formula(void) {
    TEST_CASE("zgemm3m_batch_strided: non-unit stride batches match explicit formula and preserve NAN guards");
    {
        double_complex a[12] = {zc(1.0, 0.5),  zc(-2.0, 1.0),   zc(0.5, -1.5), zc(3.0, 0.25),
                                zc(NAN, NAN),  zc(NAN, NAN),    zc(2.0, -0.5), zc(1.5, 0.75),
                                zc(-1.0, 2.0), zc(0.25, -1.25), zc(NAN, NAN),  zc(NAN, NAN)};
        double_complex b[12] = {zc(0.25, -0.5), zc(1.0, 1.25), zc(-1.5, 0.75), zc(2.0, -0.25),
                                zc(NAN, NAN),   zc(NAN, NAN),  zc(-2.0, 0.5),  zc(0.75, -1.0),
                                zc(1.25, 0.25), zc(-0.5, 1.5), zc(NAN, NAN),   zc(NAN, NAN)};
        double_complex c[12] = {zc(0.5, -1.0), zc(1.5, 0.25),   zc(2.0, -0.5), zc(-0.25, 0.75),
                                zc(NAN, NAN),  zc(NAN, NAN),    zc(-1.5, 0.5), zc(0.25, -2.0),
                                zc(1.0, 0.75), zc(-0.5, -1.25), zc(NAN, NAN),  zc(NAN, NAN)};
        double_complex expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_z('N', 'N', 2, 2, 2, zc(0.75, -0.25), a, 2, b, 2, zc(-0.5, 0.25), c, 2, expected);
        expected_gemm_batch_z('N', 'N', 2, 2, 2, zc(0.75, -0.25), a + 6, 2, b + 6, 2, zc(-0.5, 0.25), c + 6, 2,
                              expected + 6);

        zgemm3m_batch_strided('N', 'N', 2, 2, 2, zc(0.75, -0.25), a, 2, 6LL, b, 2, 6LL, zc(-0.5, 0.25), c, 2, 6LL, 2);

        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 12, 1.0e-12), "non-unit stride full buffer");
    }
}

static void test_zgemm3m_batch_strided_conjugate_transpose_matches_formula(void) {
    TEST_CASE("zgemm3m_batch_strided: conjugate-transpose batches match explicit formula");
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

        zgemm3m_batch_strided('C', 'N', 2, 2, 2, zc(1.25, -0.5), a, 2, 4LL, b, 2, 4LL, zc(-0.25, 0.5), c, 2, 4LL, 2);

        assert_matrix_close_z(c, expected, 2, 2, 2, 1.0e-12, "conjugate batch0");
        assert_matrix_close_z(c + 4, expected + 4, 2, 2, 2, 1.0e-12, "conjugate batch1");
    }
}

int main(void) {
    srand(42);
    test_zgemm3m_batch_strided_batch_count_zero_quick_return();
    test_zgemm3m_batch_strided_alpha_zero_scales_c_without_input_batches();
    test_zgemm3m_batch_strided_k_zero_scales_c_without_input_batches();
    test_zgemm3m_batch_strided_non_unit_stride_matches_formula();
    test_zgemm3m_batch_strided_conjugate_transpose_matches_formula();
    print_test_summary("zgemm3m_batch_strided");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
