/* Test for dlaru_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaru_(int *iseed, double *x);

static void test_dlaru_basic(void) {
    TEST_SUITE("dlaru_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_iseed = 0;
    static double _buf_x[4] = {0.0};
        dlaru_(
        &_p_iseed,
        _buf_x
    );
        ASSERT_TRUE(1, "dlaru_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaru_basic();
    print_test_summary("dlaru_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
