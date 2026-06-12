/* Test for cpttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_cpttrf_basic(void) {
    TEST_SUITE("cpttrf_ basic");
    TEST_CASE("n=0 quick-return preserves guards");
    {
        int n = 0;
        float d[1] = {NAN};
        float _Complex e[1] = {make_cf(1.0F, -2.0F)};
        int info = -123;
        const float expected_d[1] = {NAN};
        const float _Complex expected_e[1] = {make_cf(1.0F, -2.0F)};

        cpttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "cpttrf n=0 info");
        ASSERT_TRUE(compare_float_array_ieee(d, expected_d, 1, 0.0F), "cpttrf preserves d");
        ASSERT_TRUE(compare_complex_float_array_ieee(e, expected_e, 1, 0.0F), "cpttrf preserves e");
    }

    TEST_CASE("1x1 positive diagonal leaves data unchanged");
    {
        int n = 1;
        float d[1] = {4.0F};
        float _Complex e[1] = {make_cf(1.0F, -2.0F)};
        int info = -123;
        const float _Complex expected_e[1] = {make_cf(1.0F, -2.0F)};

        cpttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "cpttrf 1x1 info");
        ASSERT_EQ_FLT(d[0], 4.0F, 0.0F, "cpttrf 1x1 diagonal");
        ASSERT_TRUE(compare_complex_float_array_ieee(e, expected_e, 1, 0.0F), "cpttrf 1x1 offdiagonal untouched");
    }

    TEST_CASE("2x2 Hermitian tridiagonal factorization stores the bidiagonal multiplier");
    {
        int n = 2;
        float d[2] = {4.0F, 5.0F};
        float _Complex e[1] = {make_cf(1.0F, 1.0F)};
        int info = -123;

        cpttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "cpttrf 2x2 info");
        ASSERT_EQ_FLT(d[0], 4.0F, 0.0F, "cpttrf 2x2 first diagonal");
        ASSERT_EQ_FLT(d[1], 4.5F, 1.0E-6F, "cpttrf 2x2 Schur complement diagonal");
        ASSERT_EQ_FLT(__real__(e[0]), 0.25F, 1.0E-7F, "cpttrf 2x2 multiplier real part");
        ASSERT_EQ_FLT(__imag__(e[0]), 0.25F, 1.0E-7F, "cpttrf 2x2 multiplier imag part");
    }

    TEST_CASE("Nonpositive leading pivot reports the failing index");
    {
        int n = 1;
        float d[1] = {0.0F};
        float _Complex e[1] = {make_cf(0.0F, 0.0F)};
        int info = -123;

        cpttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(1, info, "cpttrf nonpositive pivot info");
    }
}

int main(void) {
    srand(42);
    test_cpttrf_basic();
    print_test_summary("cpttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
