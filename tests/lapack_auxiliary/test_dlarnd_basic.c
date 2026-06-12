/* Tests for dlarnd_ */
#include "../test_common.h"
#include <stdlib.h>

extern double dlarnd_(int *idist, int *iseed);

static void test_dlarnd_basic(void) {
    TEST_SUITE("dlarnd_ basic");

    TEST_CASE("idist=1 returns the first uniform value and updates the seed once");
    {
        int idist = 1;
        int iseed[4] = {1, 2, 3, 5};
        double x = dlarnd_(&idist, iseed);

        ASSERT_EQ_DBL(x, 0.686639602734235, 1.0e-15, "dlarnd uniform(0,1)");
        ASSERT_EQ_INT(iseed[0], 2812, "dlarnd seed0 after idist1");
        ASSERT_EQ_INT(iseed[1], 1948, "dlarnd seed1 after idist1");
        ASSERT_EQ_INT(iseed[2], 3806, "dlarnd seed2 after idist1");
        ASSERT_EQ_INT(iseed[3], 457, "dlarnd seed3 after idist1");
    }

    TEST_CASE("idist=2 maps the first uniform draw into (-1,1)");
    {
        int idist = 2;
        int iseed[4] = {1, 2, 3, 5};
        double x = dlarnd_(&idist, iseed);

        ASSERT_EQ_DBL(x, 0.373279205468470, 1.0e-15, "dlarnd uniform(-1,1)");
        ASSERT_EQ_INT(iseed[0], 2812, "dlarnd seed0 after idist2");
        ASSERT_EQ_INT(iseed[1], 1948, "dlarnd seed1 after idist2");
        ASSERT_EQ_INT(iseed[2], 3806, "dlarnd seed2 after idist2");
        ASSERT_EQ_INT(iseed[3], 457, "dlarnd seed3 after idist2");
    }

    TEST_CASE("idist=3 uses Box-Muller and updates the seed twice");
    {
        int idist = 3;
        int iseed[4] = {1, 2, 3, 5};
        double x = dlarnd_(&idist, iseed);

        ASSERT_EQ_DBL(x, 0.733491203407229, 1.0e-12, "dlarnd normal(0,1)");
        ASSERT_EQ_INT(iseed[0], 3729, "dlarnd seed0 after idist3");
        ASSERT_EQ_INT(iseed[1], 1118, "dlarnd seed1 after idist3");
        ASSERT_EQ_INT(iseed[2], 1726, "dlarnd seed2 after idist3");
        ASSERT_EQ_INT(iseed[3], 1629, "dlarnd seed3 after idist3");
    }
}

int main(void) {
    srand(42);
    test_dlarnd_basic();
    print_test_summary("dlarnd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
