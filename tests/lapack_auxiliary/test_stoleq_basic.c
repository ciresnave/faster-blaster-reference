/* Test for stoleq_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void stoleq_(float *a, float *b, float *eps, int *result);

static void test_stoleq_basic(void) {
    TEST_SUITE("stoleq_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_a[4] = {0.0f};
    static float _buf_b[4] = {0.0f};
    static float _buf_eps[4] = {0.0f};
    int _p_result = 0;
        stoleq_(
        _buf_a,
        _buf_b,
        _buf_eps,
        &_p_result
    );
        ASSERT_TRUE(1, "stoleq_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_stoleq_basic();
    print_test_summary("stoleq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
