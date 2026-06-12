/* Tests for slaru_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slaru_(int *iseed, float *x);

static int next_seed(int seed) {
    long long state = (seed <= 0) ? 1LL : (long long)seed;
    state = (state * 16807LL) % 2147483647LL;
    return (int)state;
}

static void test_slaru_basic(void) {
    TEST_SUITE("slaru_ basic");

    TEST_CASE("Advances the seed and returns the corresponding uniform value");
    {
        int iseed = 1;
        float x = -1.0F;
        int expected_seed = next_seed(iseed);
        float expected_x = (float)expected_seed / 2147483647.0F;

        slaru_(&iseed, &x);

        ASSERT_EQ_INT(iseed, expected_seed, "slaru updates seed");
        ASSERT_EQ_FLT(x, expected_x, 1.0e-7F, "slaru returns scaled uniform value");
        ASSERT_TRUE(x > 0.0F && x < 1.0F, "slaru result lies in (0,1)");
    }

    TEST_CASE("Treats nonpositive seed as one");
    {
        int iseed = 0;
        float x = -1.0F;
        int expected_seed = next_seed(iseed);
        float expected_x = (float)expected_seed / 2147483647.0F;

        slaru_(&iseed, &x);

        ASSERT_EQ_INT(iseed, expected_seed, "slaru resets zero seed");
        ASSERT_EQ_FLT(x, expected_x, 1.0e-7F, "slaru uses reset seed value");
    }
}

int main(void) {
    srand(42);
    test_slaru_basic();
    print_test_summary("slaru_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
