/* Test for dlarrr_ */
#include "../test_common.h"

extern void dlarrr_(int *n, double *d, double *e, int *info);

static void test_dlarrr_basic(void) {
    TEST_SUITE("dlarrr_ basic");
    TEST_CASE("Quick returns for empty input");
    {
        int n = 0;
        double d[1] = {0.0};
        double e[1] = {3.0};
        int info = -1;

        dlarrr_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "dlarrr empty info");
        ASSERT_EQ_DBL(3.0, e[0], 0.0, "dlarrr empty leaves e untouched");
    }
    TEST_CASE("Accepts a scaled diagonally dominant tridiagonal");
    {
        int n = 3;
        double d[3] = {4.0, 5.0, 6.0};
        double e[3] = {0.2, 0.2, 7.0};
        int info = -1;

        dlarrr_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "dlarrr relative-accuracy info");
        ASSERT_EQ_DBL(0.0, e[2], 0.0, "dlarrr zeroes trailing e entry");
    }
    TEST_CASE("Rejects a poorly conditioned scaled representation");
    {
        int n = 3;
        double d[3] = {1.0, 1.0, 1.0};
        double e[3] = {0.7, 0.7, 5.0};
        int info = -1;

        dlarrr_(&n, d, e, &info);

        ASSERT_EQ_INT(1, info, "dlarrr absolute-accuracy-only info");
        ASSERT_EQ_DBL(0.0, e[2], 0.0, "dlarrr still zeroes trailing e entry");
    }
}

int main(void) {
    srand(42);
    test_dlarrr_basic();
    print_test_summary("dlarrr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
