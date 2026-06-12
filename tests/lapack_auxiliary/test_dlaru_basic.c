/* Tests for dlaru_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlaru_(int *iseed, double *x);

static int next_seed(int seed) {
    long long state = (seed <= 0) ? 1LL : (long long)seed;
    state = (state * 16807LL) % 2147483647LL;
    return (int)state;
}

static void test_dlaru_basic(void) {
    TEST_SUITE("dlaru_ basic");

    TEST_CASE("Advances the seed and returns the corresponding uniform value");
    {
        int iseed = 1;
        double x = -1.0;
        int expected_seed = next_seed(iseed);
        double expected_x = (double)expected_seed / 2147483647.0;

        dlaru_(&iseed, &x);

        ASSERT_EQ_INT(iseed, expected_seed, "dlaru updates seed");
        ASSERT_EQ_DBL(x, expected_x, 1.0e-15, "dlaru returns scaled uniform value");
        ASSERT_TRUE(x > 0.0 && x < 1.0, "dlaru result lies in (0,1)");
    }

    TEST_CASE("Treats zero seed as one");
    {
        int iseed = 0;
        double x = -1.0;
        int expected_seed = next_seed(iseed);
        double expected_x = (double)expected_seed / 2147483647.0;

        dlaru_(&iseed, &x);

        ASSERT_EQ_INT(iseed, expected_seed, "dlaru resets zero seed");
        ASSERT_EQ_DBL(x, expected_x, 1.0e-15, "dlaru uses reset seed value");
    }
}

int main(void) {
    srand(42);
    test_dlaru_basic();
    print_test_summary("dlaru_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
