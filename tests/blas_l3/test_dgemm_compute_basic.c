/* Stronger coverage for dgemm_compute */
#include "../test_common.h"
#include <math.h>
#include <string.h>

extern void dgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                          const double *a, const int *lda, const double *b, const int *ldb, const double *beta,
                          double *c, const int *ldc);

static int matrix_index(int ld, int row, int col) {
    return row + (col * ld);
}

static double gemm_entry_d(const double *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[matrix_index(ld, row, col)];
    }

    return matrix[col + (row * ld)];
}

static void expected_gemm_compute_d(char transa, char transb, int m, int n, int k, const double *a, int lda,
                                    const double *b, int ldb, const double *beta, const double *c_in, int ldc,
                                    double *expected) {
    const double beta_value = beta ? *beta : 0.0;

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double value = beta ? (beta_value * c_in[matrix_index(ldc, row, col)]) : 0.0;

            for (int depth = 0; depth < k; ++depth) {
                value += gemm_entry_d(a, lda, transa, row, depth) * gemm_entry_d(b, ldb, transb, depth, col);
            }

            expected[matrix_index(ldc, row, col)] = value;
        }
    }
}

static void test_dgemm_compute_n_zero_quick_return(void) {
    TEST_SUITE("DGEMM_COMPUTE basic");
    TEST_CASE("dgemm_compute: n=0 quick return leaves output unchanged");
    {
        const char trans = 'N';
        const int m = 2;
        const int n = 0;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 2;
        const double beta = -0.5;
        double a[4] = {1.0, -2.0, 0.5, 3.0};
        double b[4] = {0.25, 1.0, -1.5, 2.0};
        double c[4] = {NAN, -0.0, INFINITY, -INFINITY};
        double expected[4] = {NAN, -0.0, INFINITY, -INFINITY};

        dgemm_compute(&trans, &trans, &m, &n, &k, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 0.0), "n zero");
    }
}

static void test_dgemm_compute_null_beta_transpose_matches_formula(void) {
    TEST_CASE("dgemm_compute: null beta defaults to zero and transpose matches formula");
    {
        const char transa = 'T';
        const char transb = 'N';
        const int m = 2;
        const int n = 2;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 2;
        double a[4] = {1.0, 3.0, 2.0, 4.0};
        double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c[4] = {NAN, NAN, NAN, NAN};
        double expected[4] = {0.0, 0.0, 0.0, 0.0};

        expected_gemm_compute_d(transa, transb, m, n, k, a, lda, b, ldb, NULL, c, ldc, expected);
        dgemm_compute(&transa, &transb, &m, &n, &k, a, &lda, b, &ldb, NULL, c, &ldc);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 1.0e-12), "null beta transpose");
    }
}

static void test_dgemm_compute_padded_ldc_preserves_nan_guards(void) {
    TEST_CASE("dgemm_compute: padded ldc preserves NAN guards");
    {
        const char trans = 'N';
        const int m = 2;
        const int n = 2;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 3;
        const double beta = 0.25;
        double a[4] = {1.0, 3.0, 2.0, 4.0};
        double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c[6] = {0.5, -1.0, NAN, 1.5, -2.0, -INFINITY};
        double expected[6];
        double a_expected[4];
        double b_expected[4];

        memcpy(expected, c, sizeof(c));
        memcpy(a_expected, a, sizeof(a));
        memcpy(b_expected, b, sizeof(b));
        expected_gemm_compute_d(trans, trans, m, n, k, a, lda, b, ldb, &beta, c, ldc, expected);
        dgemm_compute(&trans, &trans, &m, &n, &k, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_double_array_ieee(a, a_expected, 4, 0.0), "A unchanged");
        ASSERT_TRUE(compare_double_array_ieee(b, b_expected, 4, 0.0), "B unchanged");
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 6, 1.0e-12), "padded ldc");
    }
}

int main(void) {
    srand(42);
    test_dgemm_compute_n_zero_quick_return();
    test_dgemm_compute_null_beta_transpose_matches_formula();
    test_dgemm_compute_padded_ldc_preserves_nan_guards();
    print_test_summary("dgemm_compute");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
