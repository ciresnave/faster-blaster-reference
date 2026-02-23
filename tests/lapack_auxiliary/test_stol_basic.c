/* Test for stol_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void stol_(float *a, float *eps, float *tol);

static void test_stol_basic(void) {
    TEST_SUITE("stol_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_a[4] = {0.0f};
    static float _buf_eps[4] = {0.0f};
    static float _buf_tol[4] = {0.0f};
        stol_(
        _buf_a,
        _buf_eps,
        _buf_tol
    );
        ASSERT_TRUE(1, "stol_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_stol_basic();
    print_test_summary("stol_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
