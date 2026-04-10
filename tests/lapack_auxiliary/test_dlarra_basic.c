/* Test for dlarra_ */
#include "../test_common.h"

extern void dlarra_(const int *n, const double *d, double *e, double *e2, int *spltpnt, const double *rtol1,
                    const double *rtol2);

static void test_dlarra_basic(void) {
    TEST_SUITE("dlarra_ basic");
    TEST_CASE("Quick return for n <= 1");
    {
        int n = 1;
        double d[1] = {4.0};
        double e[1] = {7.0};
        double e2[1] = {49.0};
        int spltpnt = 0;
        double rtol1 = 0.1;
        double rtol2 = 0.1;

        dlarra_(&n, d, e, e2, &spltpnt, &rtol1, &rtol2);

        ASSERT_EQ_INT(1, spltpnt, "dlarra singleton split point");
        ASSERT_EQ_DBL(7.0, e[0], 0.0, "dlarra singleton keeps e");
        ASSERT_EQ_DBL(49.0, e2[0], 0.0, "dlarra singleton keeps e2");
    }
    TEST_CASE("Splits at first small off-diagonal");
    {
        int n = 4;
        double d[4] = {4.0, 5.0, 6.0, 7.0};
        double e[4] = {0.20, 0.80, 0.90, 0.0};
        double e2[4] = {0.04, 0.64, 0.81, 0.0};
        int spltpnt = 0;
        double rtol1 = 0.02;
        double rtol2 = 0.03;

        dlarra_(&n, d, e, e2, &spltpnt, &rtol1, &rtol2);

        ASSERT_EQ_INT(1, spltpnt, "dlarra split point");
        ASSERT_EQ_DBL(0.0, e[0], 0.0, "dlarra zeroed e at split");
        ASSERT_EQ_DBL(0.0, e2[0], 0.0, "dlarra zeroed e2 at split");
        ASSERT_EQ_DBL(0.80, e[1], 0.0, "dlarra keeps later e");
    }
    TEST_CASE("Leaves matrix unsplit when couplings stay large");
    {
        int n = 4;
        double d[4] = {4.0, 5.0, 6.0, 7.0};
        double e[4] = {0.50, 0.80, 0.90, 0.0};
        double e2[4] = {0.25, 0.64, 0.81, 0.0};
        int spltpnt = 0;
        double rtol1 = 0.01;
        double rtol2 = 0.01;

        dlarra_(&n, d, e, e2, &spltpnt, &rtol1, &rtol2);

        ASSERT_EQ_INT(4, spltpnt, "dlarra no split point");
        ASSERT_EQ_DBL(0.50, e[0], 0.0, "dlarra keeps e when no split");
    }
}

int main(void) {
    srand(42);
    test_dlarra_basic();
    print_test_summary("dlarra_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
