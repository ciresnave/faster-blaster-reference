/* Tests for slarnd_ */
#include "../test_common.h"
#include <stdlib.h>

extern float slarnd_(int *idist, int *iseed);

static void test_slarnd_basic(void) {
    TEST_SUITE("slarnd_ basic");

    TEST_CASE("idist=1 returns the first uniform value and updates the seed once");
    {
        int idist = 1;
        int iseed[4] = {1, 2, 3, 5};
        float x = slarnd_(&idist, iseed);

        ASSERT_EQ_FLT(x, 0.686639602734235F, 1.0e-6F, "slarnd uniform(0,1)");
        ASSERT_EQ_INT(iseed[0], 2812, "slarnd seed0 after idist1");
        ASSERT_EQ_INT(iseed[1], 1948, "slarnd seed1 after idist1");
        ASSERT_EQ_INT(iseed[2], 3806, "slarnd seed2 after idist1");
        ASSERT_EQ_INT(iseed[3], 457, "slarnd seed3 after idist1");
    }

    TEST_CASE("idist=2 maps the first uniform draw into (-1,1)");
    {
        int idist = 2;
        int iseed[4] = {1, 2, 3, 5};
        float x = slarnd_(&idist, iseed);

        ASSERT_EQ_FLT(x, 0.373279205468470F, 1.0e-6F, "slarnd uniform(-1,1)");
        ASSERT_EQ_INT(iseed[0], 2812, "slarnd seed0 after idist2");
        ASSERT_EQ_INT(iseed[1], 1948, "slarnd seed1 after idist2");
        ASSERT_EQ_INT(iseed[2], 3806, "slarnd seed2 after idist2");
        ASSERT_EQ_INT(iseed[3], 457, "slarnd seed3 after idist2");
    }

    TEST_CASE("idist=3 uses Box-Muller and updates the seed twice");
    {
        int idist = 3;
        int iseed[4] = {1, 2, 3, 5};
        float x = slarnd_(&idist, iseed);

        ASSERT_EQ_FLT(x, 0.733491203407229F, 2.0e-6F, "slarnd normal(0,1)");
        ASSERT_EQ_INT(iseed[0], 3729, "slarnd seed0 after idist3");
        ASSERT_EQ_INT(iseed[1], 1118, "slarnd seed1 after idist3");
        ASSERT_EQ_INT(iseed[2], 1726, "slarnd seed2 after idist3");
        ASSERT_EQ_INT(iseed[3], 1629, "slarnd seed3 after idist3");
    }
}

int main(void) {
    srand(42);
    test_slarnd_basic();
    print_test_summary("slarnd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
