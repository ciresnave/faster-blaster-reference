/* Test for dpttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dpttrs_basic(void) {
    TEST_SUITE("dpttrs_ basic");

    TEST_CASE("negative sizes and short ldb report argument errors");
    {
        int n = -1;
        int nrhs = 1;
        double d[2] = {4.0, 4.0};
        double e[1] = {0.5};
        double b[2] = {8.0, 12.0};
        int ldb = 2;
        int info = 0;

        dpttrs_(&n, &nrhs, d, e, b, &ldb, &info);
        ASSERT_EQ_INT(-1, info, "dpttrs negative n info");

        n = 2;
        nrhs = -1;
        info = 0;
        dpttrs_(&n, &nrhs, d, e, b, &ldb, &info);
        ASSERT_EQ_INT(-2, info, "dpttrs negative nrhs info");

        nrhs = 1;
        ldb = 1;
        info = 0;
        dpttrs_(&n, &nrhs, d, e, b, &ldb, &info);
        ASSERT_EQ_INT(-6, info, "dpttrs short ldb info");
    }

    TEST_CASE("n=0 quick-return preserves guards");
    {
        int n = 0;
        int nrhs = 1;
        double d[1] = {NAN};
        double e[1] = {INFINITY};
        double b[1] = {-0.0};
        int ldb = 1;
        int info = -123;
        const double expected_d[1] = {NAN};
        const double expected_e[1] = {INFINITY};
        const double expected_b[1] = {-0.0};

        dpttrs_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpttrs n=0 info");
        ASSERT_TRUE(compare_double_array_ieee(d, expected_d, 1, 0.0), "dpttrs preserves d");
        ASSERT_TRUE(compare_double_array_ieee(e, expected_e, 1, 0.0), "dpttrs preserves e");
        ASSERT_TRUE(compare_double_array_ieee(b, expected_b, 1, 0.0), "dpttrs preserves B");
    }

    TEST_CASE("1x1 solve scales rhs by diagonal");
    {
        int n = 1;
        int nrhs = 1;
        double d[1] = {4.0};
        double e[1] = {9.0};
        double b[1] = {8.0};
        int ldb = 1;
        int info = -123;

        dpttrs_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpttrs 1x1 info");
        ASSERT_EQ_DBL(b[0], 2.0, 1.0E-12, "dpttrs 1x1 solution");
        ASSERT_EQ_DBL(e[0], 9.0, 0.0, "dpttrs 1x1 offdiagonal untouched");
    }

    TEST_CASE("nrhs=0 quick-return preserves right hand side");
    {
        int n = 2;
        int nrhs = 0;
        double d[2] = {4.0, 4.0};
        double e[1] = {0.5};
        double b[2] = {8.0, 12.0};
        int ldb = 2;
        int info = -123;

        dpttrs_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpttrs nrhs=0 info");
        ASSERT_EQ_DBL(b[0], 8.0, 0.0, "dpttrs nrhs=0 preserves b[0]");
        ASSERT_EQ_DBL(b[1], 12.0, 0.0, "dpttrs nrhs=0 preserves b[1]");
    }

    TEST_CASE("2x2 factor solve supports multiple right hand sides");
    {
        int n = 2;
        int nrhs = 2;
        double d[2] = {4.0, 4.0};
        double e[1] = {0.5};
        double b[4] = {8.0, 12.0, 6.0, -1.0};
        int ldb = 2;
        int info = -123;

        dpttrs_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpttrs 2x2 multi-rhs info");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0E-12, "dpttrs rhs0 x[0]");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0E-12, "dpttrs rhs0 x[1]");
        ASSERT_EQ_DBL(b[2], 2.0, 1.0E-12, "dpttrs rhs1 x[0]");
        ASSERT_EQ_DBL(b[3], -1.0, 1.0E-12, "dpttrs rhs1 x[1]");
    }

    TEST_CASE("zero diagonal skips scaling but still applies substitutions");
    {
        int n = 2;
        int nrhs = 1;
        double d[2] = {2.0, 0.0};
        double e[1] = {0.5};
        double b[2] = {4.0, 5.0};
        int ldb = 2;
        int info = -123;

        dpttrs_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dpttrs zero diagonal info");
        ASSERT_EQ_DBL(b[0], 0.5, 1.0E-12, "dpttrs zero diagonal x[0]");
        ASSERT_EQ_DBL(b[1], 3.0, 1.0E-12, "dpttrs zero diagonal x[1]");
    }
}

int main(void) {
    srand(42);
    test_dpttrs_basic();
    print_test_summary("dpttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
