/* Test for srscl2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void srscl2_(int *n, float *alpha, float *x, int *incx, int *info);

static void test_srscl2_basic(void) {
    TEST_SUITE("srscl2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_alpha[4] = {0.0f};
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
    int _p_info = 0;
        srscl2_(
        &_p_n,
        _buf_alpha,
        _buf_x,
        &_p_incx,
        &_p_info
    );
        ASSERT_TRUE(1, "srscl2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_srscl2_basic();
    print_test_summary("srscl2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
