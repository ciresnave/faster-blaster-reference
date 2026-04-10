/* Test for dlaneg_ */
#include "../test_common.h"

extern int dlaneg_(const int *n, const double *d, const double *lld, const double *sigma, const double *pivmin,
                   const int *r);

static void test_dlaneg_basic(void) {
    TEST_SUITE("dlaneg_ basic");
    TEST_CASE("Returns zero for negative size");
    {
        int n = -1;
        double d[1] = {0.0};
        double lld[1] = {0.0};
        double sigma = 0.0;
        double pivmin = 0.0;
        int twist = 3;
        int result = dlaneg_(&n, d, lld, &sigma, &pivmin, &twist);

        ASSERT_EQ_INT(0, result, "dlaneg negative n result");
        ASSERT_EQ_INT(3, twist, "dlaneg leaves twist unchanged");
    }
    TEST_CASE("Counts diagonal entries below sigma");
    {
        int n = 4;
        double d[4] = {0.5, 2.0, -1.0, 3.0};
        double lld[4] = {9.0, 8.0, 7.0, 6.0};
        double sigma = 1.0;
        double pivmin = 1.0e-12;
        int twist = 2;
        int result = dlaneg_(&n, d, lld, &sigma, &pivmin, &twist);

        ASSERT_EQ_INT(2, result, "dlaneg count");
        ASSERT_EQ_INT(2, twist, "dlaneg preserves twist input");
    }
}

int main(void) {
    srand(42);
    test_dlaneg_basic();
    print_test_summary("dlaneg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
