/* Test for slarrr_ */
#include "../test_common.h"

extern void slarrr_(int *n, float *d, float *e, int *info);

static void test_slarrr_basic(void) {
    TEST_SUITE("slarrr_ basic");
    TEST_CASE("Quick returns for empty input");
    {
        int n = 0;
        float d[1] = {0.0F};
        float e[1] = {3.0F};
        int info = -1;

        slarrr_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "slarrr empty info");
        ASSERT_EQ_FLT(3.0F, e[0], 0.0F, "slarrr empty leaves e untouched");
    }
    TEST_CASE("Accepts a scaled diagonally dominant tridiagonal");
    {
        int n = 3;
        float d[3] = {4.0F, 5.0F, 6.0F};
        float e[3] = {0.2F, 0.2F, 7.0F};
        int info = -1;

        slarrr_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "slarrr relative-accuracy info");
        ASSERT_EQ_FLT(0.0F, e[2], 0.0F, "slarrr zeroes trailing e entry");
    }
    TEST_CASE("Rejects a poorly conditioned scaled representation");
    {
        int n = 3;
        float d[3] = {1.0F, 1.0F, 1.0F};
        float e[3] = {0.7F, 0.7F, 5.0F};
        int info = -1;

        slarrr_(&n, d, e, &info);

        ASSERT_EQ_INT(1, info, "slarrr absolute-accuracy-only info");
        ASSERT_EQ_FLT(0.0F, e[2], 0.0F, "slarrr still zeroes trailing e entry");
    }
}

int main(void) {
    srand(42);
    test_slarrr_basic();
    print_test_summary("slarrr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
