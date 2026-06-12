/* Stronger coverage for zgemm_compute */
#include "../test_common.h"
#include <math.h>
#include <string.h>

extern void zgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                          const double _Complex *a, const int *lda, const double _Complex *b, const int *ldb,
                          const double _Complex *beta, double _Complex *c, const int *ldc);

static double _Complex zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static int matrix_index(int ld, int row, int col) {
    return row + (col * ld);
}

static double _Complex conjugate_z(double _Complex value) {
    return zc(__real__(value), -__imag__(value));
}

static double _Complex gemm_entry_z(const double _Complex *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[matrix_index(ld, row, col)];
    }

    if (trans == 'T' || trans == 't') {
        return matrix[col + (row * ld)];
    }

    return conjugate_z(matrix[col + (row * ld)]);
}

static void expected_gemm_compute_z(char transa, char transb, int m, int n, int k, const double _Complex *a, int lda,
                                    const double _Complex *b, int ldb, const double _Complex *beta,
                                    const double _Complex *c_in, int ldc, double _Complex *expected) {
    const double _Complex beta_value = beta ? *beta : zc(0.0, 0.0);

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double _Complex value = beta ? (beta_value * c_in[matrix_index(ldc, row, col)]) : zc(0.0, 0.0);

            for (int depth = 0; depth < k; ++depth) {
                value += gemm_entry_z(a, lda, transa, row, depth) * gemm_entry_z(b, ldb, transb, depth, col);
            }

            expected[matrix_index(ldc, row, col)] = value;
        }
    }
}

static void test_zgemm_compute_n_zero_quick_return(void) {
    TEST_SUITE("ZGEMM_COMPUTE basic");
    TEST_CASE("zgemm_compute: n=0 quick return leaves output unchanged");
    {
        const char trans = 'N';
        const int m = 2;
        const int n = 0;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 2;
        const double _Complex beta = zc(-0.5, 0.25);
        double _Complex a[4] = {zc(NAN, -INFINITY), zc(INFINITY, NAN), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                                zc(-INFINITY, 0.0)};
        double _Complex b[4] = {zc(-INFINITY, NAN), zc(NAN, -0.0), zc(INFINITY, -INFINITY),
                                zc(-DBL_TRUE_MIN, DBL_TRUE_MIN)};
        double _Complex c[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                                zc(-INFINITY, NAN)};
        double _Complex expected[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                                       zc(-INFINITY, NAN)};

        zgemm_compute(&trans, &trans, &m, &n, &k, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 4, 0.0), "n zero");
    }
}

static void test_zgemm_compute_null_beta_conjugate_transpose_matches_formula(void) {
    TEST_CASE("zgemm_compute: null beta defaults to zero and conjugate-transpose matches formula");
    {
        const char transa = 'C';
        const char transb = 'N';
        const int m = 2;
        const int n = 2;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 2;
        double _Complex a[4] = {zc(1.0, 2.0), zc(-2.0, 0.5), zc(0.5, -1.5), zc(3.0, 0.25)};
        double _Complex b[4] = {zc(0.25, -1.5), zc(2.0, 0.5), zc(1.0, -0.25), zc(-0.5, 1.0)};
        double _Complex c[4] = {zc(NAN, NAN), zc(NAN, NAN), zc(NAN, NAN), zc(NAN, NAN)};
        double _Complex expected[4] = {zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0)};

        expected_gemm_compute_z(transa, transb, m, n, k, a, lda, b, ldb, NULL, c, ldc, expected);
        zgemm_compute(&transa, &transb, &m, &n, &k, a, &lda, b, &ldb, NULL, c, &ldc);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 4, 1.0e-12), "null beta conjugate");
    }
}

static void test_zgemm_compute_padded_ldc_preserves_nan_guards(void) {
    TEST_CASE("zgemm_compute: padded ldc preserves NAN guards");
    {
        const char trans = 'N';
        const int m = 2;
        const int n = 2;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 3;
        const double _Complex beta = zc(-0.25, 0.5);
        double _Complex a[4] = {zc(1.0, 0.5), zc(-2.0, 1.0), zc(0.5, -1.5), zc(3.0, 0.25)};
        double _Complex b[4] = {zc(0.25, -0.5), zc(1.0, 1.25), zc(-1.5, 0.75), zc(2.0, -0.25)};
        double _Complex c[6] = {zc(0.5, -1.0), zc(1.5, 0.25),   zc(NAN, -INFINITY),
                                zc(2.0, -0.5), zc(-0.25, 0.75), zc(INFINITY, NAN)};
        double _Complex expected[6];
        double _Complex a_expected[4];
        double _Complex b_expected[4];

        memcpy(expected, c, sizeof(c));
        memcpy(a_expected, a, sizeof(a));
        memcpy(b_expected, b, sizeof(b));
        expected_gemm_compute_z(trans, trans, m, n, k, a, lda, b, ldb, &beta, c, ldc, expected);
        zgemm_compute(&trans, &trans, &m, &n, &k, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_complex_double_array_ieee(a, a_expected, 4, 0.0), "A unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(b, b_expected, 4, 0.0), "B unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 6, 1.0e-12), "padded ldc");
    }
}

int main(void) {
    srand(42);
    test_zgemm_compute_n_zero_quick_return();
    test_zgemm_compute_null_beta_conjugate_transpose_matches_formula();
    test_zgemm_compute_padded_ldc_preserves_nan_guards();
    print_test_summary("zgemm_compute");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
