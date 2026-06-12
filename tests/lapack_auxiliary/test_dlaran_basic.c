/* Tests for dlaran_ */
#include "../test_common.h"

extern double dlaran_(int *iseed);

static void test_dlaran_basic(void) {
    TEST_SUITE("dlaran_ basic");

    TEST_CASE("First call matches the Netlib recurrence");
    {
        int iseed[4] = {1, 2, 3, 5};
        double x = dlaran_(iseed);

        ASSERT_EQ_DBL(x, 0.686639602734235, 1.0e-15, "dlaran first draw");
        ASSERT_EQ_INT(iseed[0], 2812, "dlaran first seed0");
        ASSERT_EQ_INT(iseed[1], 1948, "dlaran first seed1");
        ASSERT_EQ_INT(iseed[2], 3806, "dlaran first seed2");
        ASSERT_EQ_INT(iseed[3], 457, "dlaran first seed3");
    }

    TEST_CASE("Second call continues the recurrence deterministically");
    {
        int iseed[4] = {1, 2, 3, 5};
        double x1 = dlaran_(iseed);
        double x2 = dlaran_(iseed);

        ASSERT_EQ_DBL(x1, 0.686639602734235, 1.0e-15, "dlaran second-case first draw");
        ASSERT_EQ_DBL(x2, 0.910467053740252, 1.0e-15, "dlaran second draw");
        ASSERT_EQ_INT(iseed[0], 3729, "dlaran second seed0");
        ASSERT_EQ_INT(iseed[1], 1118, "dlaran second seed1");
        ASSERT_EQ_INT(iseed[2], 1726, "dlaran second seed2");
        ASSERT_EQ_INT(iseed[3], 1629, "dlaran second seed3");
    }
}

int main(void) {
    test_dlaran_basic();
    print_test_summary("dlaran_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}