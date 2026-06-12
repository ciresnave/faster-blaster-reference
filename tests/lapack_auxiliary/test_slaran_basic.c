/* Tests for slaran_ */
#include "../test_common.h"

extern float slaran_(int *iseed);

static void test_slaran_basic(void) {
    TEST_SUITE("slaran_ basic");

    TEST_CASE("First call matches the Netlib recurrence");
    {
        int iseed[4] = {1, 2, 3, 5};
        float x = slaran_(iseed);

        ASSERT_EQ_FLT(x, 0.686639602734235F, 1.0e-6F, "slaran first draw");
        ASSERT_EQ_INT(iseed[0], 2812, "slaran first seed0");
        ASSERT_EQ_INT(iseed[1], 1948, "slaran first seed1");
        ASSERT_EQ_INT(iseed[2], 3806, "slaran first seed2");
        ASSERT_EQ_INT(iseed[3], 457, "slaran first seed3");
    }

    TEST_CASE("Second call continues the recurrence deterministically");
    {
        int iseed[4] = {1, 2, 3, 5};
        float x1 = slaran_(iseed);
        float x2 = slaran_(iseed);

        ASSERT_EQ_FLT(x1, 0.686639602734235F, 1.0e-6F, "slaran second-case first draw");
        ASSERT_EQ_FLT(x2, 0.910467053740252F, 1.0e-6F, "slaran second draw");
        ASSERT_EQ_INT(iseed[0], 3729, "slaran second seed0");
        ASSERT_EQ_INT(iseed[1], 1118, "slaran second seed1");
        ASSERT_EQ_INT(iseed[2], 1726, "slaran second seed2");
        ASSERT_EQ_INT(iseed[3], 1629, "slaran second seed3");
    }
}

int main(void) {
    test_slaran_basic();
    print_test_summary("slaran_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}