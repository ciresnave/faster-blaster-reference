/* Stronger coverage for cblas_zgemmt */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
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

static int is_zero_z(double_complex value) {
    return creal(value) == 0.0 && cimag(value) == 0.0;
}

static double_complex gemmt_entry_z(const double_complex *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[matrix_index(ld, row, col)];
    }

    if (trans == 'T' || trans == 't') {
        return matrix[col + (row * ld)];
    }

    return conjugate_z(matrix[col + (row * ld)]);
}

static void expected_gemmt_z(char uplo, char transa, char transb, int n, int k, double_complex alpha,
                             const double_complex *a, int lda, const double_complex *b, int ldb, double_complex beta,
                             const double_complex *c_in, int ldc, double_complex *expected) {
    const int upper = (uplo == 'U' || uplo == 'u');

    for (int col = 0; col < n; ++col) {
        const int row_start = upper ? 0 : col;
        const int row_end = upper ? (col + 1) : n;

        for (int row = row_start; row < row_end; ++row) {
            const int index = matrix_index(ldc, row, col);
            double_complex value = is_zero_z(beta) ? zc(0.0, 0.0) : (beta * c_in[index]);

            if (!is_zero_z(alpha) && k > 0) {
                double_complex sum = zc(0.0, 0.0);

                for (int depth = 0; depth < k; ++depth) {
                    sum += gemmt_entry_z(a, lda, transa, row, depth) * gemmt_entry_z(b, ldb, transb, depth, col);
                }

                value += alpha * sum;
            }

            expected[index] = value;
        }
    }
}

static void test_cblas_zgemmt_n_zero_quick_return(void) {
    TEST_SUITE("CBLAS_ZGEMMT basic");
    TEST_CASE("cblas_zgemmt: n=0 quick return leaves output unchanged");
    {
        double_complex a[4] = {zc(NAN, -INFINITY), zc(INFINITY, NAN), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                               zc(-INFINITY, 0.0)};
        double_complex b[4] = {zc(-INFINITY, NAN), zc(NAN, -0.0), zc(INFINITY, -INFINITY),
                               zc(-DBL_TRUE_MIN, DBL_TRUE_MIN)};
        double_complex c[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                               zc(-INFINITY, NAN)};
        double_complex expected[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                                      zc(-INFINITY, NAN)};

        cblas_zgemmt('U', 'N', 'N', 0, 2, zc(1.25, -0.5), a, 2, b, 2, zc(-0.5, 0.25), c, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 4, 0.0), "n zero");
    }
}

static void test_cblas_zgemmt_invalid_ldc_leaves_output_unchanged(void) {
    TEST_CASE("cblas_zgemmt: invalid ldc leaves output unchanged");
    {
        double_complex a[4] = {zc(1.0, 0.5), zc(-2.0, 1.0), zc(0.5, -1.5), zc(3.0, 0.25)};
        double_complex b[4] = {zc(0.25, -0.5), zc(1.0, 1.25), zc(-1.5, 0.75), zc(2.0, -0.25)};
        double_complex c[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                               zc(-INFINITY, NAN)};
        double_complex expected[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                                      zc(-INFINITY, NAN)};

        cblas_zgemmt('U', 'N', 'N', 2, 2, zc(1.25, -0.5), a, 2, b, 2, zc(-0.5, 0.25), c, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 4, 0.0), "invalid ldc");
    }
}

static void test_cblas_zgemmt_upper_triangle_preserves_nan_guards(void) {
    TEST_CASE("cblas_zgemmt: upper triangle matches formula and preserves NAN guards");
    {
        double_complex a[4] = {zc(1.0, 0.5), zc(-2.0, 1.0), zc(0.5, -1.5), zc(3.0, 0.25)};
        double_complex b[4] = {zc(0.25, -0.5), zc(1.0, 1.25), zc(-1.5, 0.75), zc(2.0, -0.25)};
        double_complex c[4] = {zc(-0.0, 0.0), zc(NAN, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                               zc(-DBL_TRUE_MIN, 0.0)};
        double_complex expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_z('U', 'N', 'N', 2, 2, zc(0.75, -0.25), a, 2, b, 2, zc(-0.5, 0.25), c, 2, expected);

        cblas_zgemmt('U', 'N', 'N', 2, 2, zc(0.75, -0.25), a, 2, b, 2, zc(-0.5, 0.25), c, 2);

        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 4, 1.0e-12), "upper triangle");
    }
}

static void test_cblas_zgemmt_lower_triangle_conjugate_transpose_matches_formula(void) {
    TEST_CASE("cblas_zgemmt: lower triangle conjugate-transpose matches formula and preserves NAN guards");
    {
        double_complex a[4] = {zc(1.0, 2.0), zc(-2.0, 0.5), zc(0.5, -1.5), zc(3.0, 0.25)};
        double_complex b[4] = {zc(0.25, -1.5), zc(2.0, 0.5), zc(1.0, -0.25), zc(-0.5, 1.0)};
        double_complex c[4] = {zc(-0.0, 0.0), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN), zc(NAN, -INFINITY),
                               zc(-DBL_TRUE_MIN, 0.0)};
        double_complex expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_z('L', 'C', 'N', 2, 2, zc(1.25, -0.5), a, 2, b, 2, zc(-0.25, 0.5), c, 2, expected);

        cblas_zgemmt('L', 'C', 'N', 2, 2, zc(1.25, -0.5), a, 2, b, 2, zc(-0.25, 0.5), c, 2);

        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 4, 1.0e-12), "lower conjugate");
    }
}

int main(void) {
    srand(42);
    test_cblas_zgemmt_n_zero_quick_return();
    test_cblas_zgemmt_invalid_ldc_leaves_output_unchanged();
    test_cblas_zgemmt_upper_triangle_preserves_nan_guards();
    test_cblas_zgemmt_lower_triangle_conjugate_transpose_matches_formula();
    print_test_summary("cblas_zgemmt");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
