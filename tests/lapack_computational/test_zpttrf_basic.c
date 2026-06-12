/* Test for zpttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zpttrf_basic(void) {
    TEST_SUITE("zpttrf_ basic");
    TEST_CASE("n=0 quick-return preserves guards");
    {
        int n = 0;
        double d[1] = {NAN};
        double _Complex e[1] = {make_zc(1.0, -2.0)};
        int info = -123;
        const double expected_d[1] = {NAN};
        const double _Complex expected_e[1] = {make_zc(1.0, -2.0)};

        zpttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "zpttrf n=0 info");
        ASSERT_TRUE(compare_double_array_ieee(d, expected_d, 1, 0.0), "zpttrf preserves d");
        ASSERT_TRUE(compare_complex_double_array_ieee(e, expected_e, 1, 0.0), "zpttrf preserves e");
    }

    TEST_CASE("1x1 positive diagonal leaves data unchanged");
    {
        int n = 1;
        double d[1] = {4.0};
        double _Complex e[1] = {make_zc(1.0, -2.0)};
        int info = -123;
        const double _Complex expected_e[1] = {make_zc(1.0, -2.0)};

        zpttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "zpttrf 1x1 info");
        ASSERT_EQ_DBL(d[0], 4.0, 0.0, "zpttrf 1x1 diagonal");
        ASSERT_TRUE(compare_complex_double_array_ieee(e, expected_e, 1, 0.0), "zpttrf 1x1 offdiagonal untouched");
    }

    TEST_CASE("2x2 Hermitian tridiagonal factorization stores the bidiagonal multiplier");
    {
        int n = 2;
        double d[2] = {4.0, 5.0};
        double _Complex e[1] = {make_zc(1.0, 1.0)};
        int info = -123;

        zpttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "zpttrf 2x2 info");
        ASSERT_EQ_DBL(d[0], 4.0, 0.0, "zpttrf 2x2 first diagonal");
        ASSERT_EQ_DBL(d[1], 4.5, 1.0E-12, "zpttrf 2x2 Schur complement diagonal");
        ASSERT_EQ_DBL(__real__(e[0]), 0.25, 1.0E-12, "zpttrf 2x2 multiplier real part");
        ASSERT_EQ_DBL(__imag__(e[0]), 0.25, 1.0E-12, "zpttrf 2x2 multiplier imag part");
    }

    TEST_CASE("Nonpositive leading pivot reports the failing index");
    {
        int n = 1;
        double d[1] = {0.0};
        double _Complex e[1] = {make_zc(0.0, 0.0)};
        int info = -123;

        zpttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(1, info, "zpttrf nonpositive pivot info");
    }
}

int main(void) {
    srand(42);
    test_zpttrf_basic();
    print_test_summary("zpttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
