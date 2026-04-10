/* Test for slaneg_ */
#include "../test_common.h"

extern int slaneg_(const int *n, const float *d, const float *lld, const float *sigma, const float *pivmin,
                   const int *r);

static void test_slaneg_basic(void) {
    TEST_SUITE("slaneg_ basic");
    TEST_CASE("Returns zero for negative size");
    {
        int n = -1;
        float d[1] = {0.0F};
        float lld[1] = {0.0F};
        float sigma = 0.0F;
        float pivmin = 0.0F;
        int twist = 3;
        int result = slaneg_(&n, d, lld, &sigma, &pivmin, &twist);

        ASSERT_EQ_INT(0, result, "slaneg negative n result");
        ASSERT_EQ_INT(3, twist, "slaneg leaves twist unchanged");
    }
    TEST_CASE("Counts diagonal entries below sigma");
    {
        int n = 4;
        float d[4] = {0.5F, 2.0F, -1.0F, 3.0F};
        float lld[4] = {9.0F, 8.0F, 7.0F, 6.0F};
        float sigma = 1.0F;
        float pivmin = 1.0e-5F;
        int twist = 2;
        int result = slaneg_(&n, d, lld, &sigma, &pivmin, &twist);

        ASSERT_EQ_INT(2, result, "slaneg count");
        ASSERT_EQ_INT(2, twist, "slaneg preserves twist input");
    }
}

int main(void) {
    srand(42);
    test_slaneg_basic();
    print_test_summary("slaneg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
