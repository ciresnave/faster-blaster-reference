/* Test for dpttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dpttrf_basic(void) {
    TEST_SUITE("dpttrf_ basic");

    TEST_CASE("negative order reports argument error");
    {
        int n = -1;
        double d[1] = {4.0};
        double e[1] = {2.0};
        int info = 0;

        dpttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(-1, info, "dpttrf negative n info");
    }

    TEST_CASE("n=0 quick-return preserves guards");
    {
        int n = 0;
        double d[1] = {NAN};
        double e[1] = {INFINITY};
        int info = -123;
        const double expected_d[1] = {NAN};
        const double expected_e[1] = {INFINITY};

        dpttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "dpttrf n=0 info");
        ASSERT_TRUE(compare_double_array_ieee(d, expected_d, 1, 0.0), "dpttrf preserves d");
        ASSERT_TRUE(compare_double_array_ieee(e, expected_e, 1, 0.0), "dpttrf preserves e");
    }

    TEST_CASE("1x1 positive diagonal leaves data unchanged");
    {
        int n = 1;
        double d[1] = {4.0};
        double e[1] = {9.0};
        int info = -123;

        dpttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "dpttrf 1x1 info");
        ASSERT_EQ_DBL(d[0], 4.0, 0.0, "dpttrf 1x1 diagonal");
        ASSERT_EQ_DBL(e[0], 9.0, 0.0, "dpttrf 1x1 offdiagonal untouched");
    }

    TEST_CASE("2x2 factorization applies the tridiagonal recurrence");
    {
        int n = 2;
        double d[2] = {4.0, 5.0};
        double e[1] = {2.0};
        int info = -123;

        dpttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "dpttrf 2x2 info");
        ASSERT_EQ_DBL(d[0], 4.0, 0.0, "dpttrf 2x2 d[0]");
        ASSERT_EQ_DBL(e[0], 0.5, 1.0E-12, "dpttrf 2x2 e[0]");
        ASSERT_EQ_DBL(d[1], 4.0, 1.0E-12, "dpttrf 2x2 d[1]");
    }

    TEST_CASE("nonpositive updated pivot reports the failing one-based index");
    {
        int n = 3;
        double d[3] = {4.0, 5.0, 1.0};
        double e[2] = {2.0, 3.0};
        int info = -123;

        dpttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(3, info, "dpttrf later pivot failure info");
        ASSERT_EQ_DBL(e[0], 0.5, 1.0E-12, "dpttrf later pivot first multiplier");
        ASSERT_EQ_DBL(d[1], 4.0, 1.0E-12, "dpttrf later pivot updated middle diagonal");
        ASSERT_EQ_DBL(e[1], 0.75, 1.0E-12, "dpttrf later pivot second multiplier");
        ASSERT_EQ_DBL(d[2], -1.25, 1.0E-12, "dpttrf later pivot updated failing diagonal");
    }
}

int main(void) {
    srand(42);
    test_dpttrf_basic();
    print_test_summary("dpttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
