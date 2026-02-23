/* Test for slassq2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slassq2_(int *n, float *x, int *incx, float *scale, float *sumsq);

static void test_slassq2_basic(void) {
    TEST_SUITE("slassq2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
    static float _buf_scale[4] = {0.0f};
    static float _buf_sumsq[4] = {0.0f};
        slassq2_(
        &_p_n,
        _buf_x,
        &_p_incx,
        _buf_scale,
        _buf_sumsq
    );
        ASSERT_TRUE(1, "slassq2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slassq2_basic();
    print_test_summary("slassq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
