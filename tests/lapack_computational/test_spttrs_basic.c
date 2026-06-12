/* Test for spttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_spttrs_basic(void) {
    TEST_SUITE("spttrs_ basic");

    TEST_CASE("negative sizes and short ldb report argument errors");
    {
        int n = -1;
        int nrhs = 1;
        float d[2] = {4.0F, 4.0F};
        float e[1] = {0.5F};
        float b[2] = {8.0F, 12.0F};
        int ldb = 2;
        int info = 0;

        spttrs_(&n, &nrhs, d, e, b, &ldb, &info);
        ASSERT_EQ_INT(-1, info, "spttrs negative n info");

        n = 2;
        nrhs = -1;
        info = 0;
        spttrs_(&n, &nrhs, d, e, b, &ldb, &info);
        ASSERT_EQ_INT(-2, info, "spttrs negative nrhs info");

        nrhs = 1;
        ldb = 1;
        info = 0;
        spttrs_(&n, &nrhs, d, e, b, &ldb, &info);
        ASSERT_EQ_INT(-6, info, "spttrs short ldb info");
    }

    TEST_CASE("n=0 quick-return preserves guards");
    {
        int n = 0;
        int nrhs = 1;
        float d[1] = {NAN};
        float e[1] = {INFINITY};
        float b[1] = {-0.0F};
        int ldb = 1;
        int info = -123;
        const float expected_d[1] = {NAN};
        const float expected_e[1] = {INFINITY};
        const float expected_b[1] = {-0.0F};

        spttrs_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spttrs n=0 info");
        ASSERT_TRUE(compare_float_array_ieee(d, expected_d, 1, 0.0F), "spttrs preserves d");
        ASSERT_TRUE(compare_float_array_ieee(e, expected_e, 1, 0.0F), "spttrs preserves e");
        ASSERT_TRUE(compare_float_array_ieee(b, expected_b, 1, 0.0F), "spttrs preserves B");
    }

    TEST_CASE("1x1 solve scales rhs by diagonal");
    {
        int n = 1;
        int nrhs = 1;
        float d[1] = {4.0F};
        float e[1] = {9.0F};
        float b[1] = {8.0F};
        int ldb = 1;
        int info = -123;

        spttrs_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spttrs 1x1 info");
        ASSERT_EQ_FLT(b[0], 2.0F, 1.0E-7F, "spttrs 1x1 solution");
        ASSERT_EQ_FLT(e[0], 9.0F, 0.0F, "spttrs 1x1 offdiagonal untouched");
    }

    TEST_CASE("nrhs=0 quick-return preserves right hand side");
    {
        int n = 2;
        int nrhs = 0;
        float d[2] = {4.0F, 4.0F};
        float e[1] = {0.5F};
        float b[2] = {8.0F, 12.0F};
        int ldb = 2;
        int info = -123;

        spttrs_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spttrs nrhs=0 info");
        ASSERT_EQ_FLT(b[0], 8.0F, 0.0F, "spttrs nrhs=0 preserves b[0]");
        ASSERT_EQ_FLT(b[1], 12.0F, 0.0F, "spttrs nrhs=0 preserves b[1]");
    }

    TEST_CASE("2x2 factor solve supports multiple right hand sides");
    {
        int n = 2;
        int nrhs = 2;
        float d[2] = {4.0F, 4.0F};
        float e[1] = {0.5F};
        float b[4] = {8.0F, 12.0F, 6.0F, -1.0F};
        int ldb = 2;
        int info = -123;

        spttrs_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spttrs 2x2 multi-rhs info");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0E-7F, "spttrs rhs0 x[0]");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0E-7F, "spttrs rhs0 x[1]");
        ASSERT_EQ_FLT(b[2], 2.0F, 1.0E-7F, "spttrs rhs1 x[0]");
        ASSERT_EQ_FLT(b[3], -1.0F, 1.0E-7F, "spttrs rhs1 x[1]");
    }

    TEST_CASE("zero diagonal skips scaling but still applies substitutions");
    {
        int n = 2;
        int nrhs = 1;
        float d[2] = {2.0F, 0.0F};
        float e[1] = {0.5F};
        float b[2] = {4.0F, 5.0F};
        int ldb = 2;
        int info = -123;

        spttrs_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "spttrs zero diagonal info");
        ASSERT_EQ_FLT(b[0], 0.5F, 1.0E-7F, "spttrs zero diagonal x[0]");
        ASSERT_EQ_FLT(b[1], 3.0F, 1.0E-7F, "spttrs zero diagonal x[1]");
    }
}

int main(void) {
    srand(42);
    test_spttrs_basic();
    print_test_summary("spttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
