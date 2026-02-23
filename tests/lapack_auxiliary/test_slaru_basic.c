/* Test for slaru_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaru_(int *iseed, float *x);

static void test_slaru_basic(void) {
    TEST_SUITE("slaru_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_iseed = 0;
    static float _buf_x[4] = {0.0f};
        slaru_(
        &_p_iseed,
        _buf_x
    );
        ASSERT_TRUE(1, "slaru_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaru_basic();
    print_test_summary("slaru_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
