/* Test for drscl2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void drscl2_(int *n, double *alpha, double *x, int *incx, int *info);

static void test_drscl2_basic(void) {
    TEST_SUITE("drscl2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_alpha[4] = {0.0};
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
    int _p_info = 0;
        drscl2_(
        &_p_n,
        _buf_alpha,
        _buf_x,
        &_p_incx,
        &_p_info
    );
        ASSERT_TRUE(1, "drscl2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_drscl2_basic();
    print_test_summary("drscl2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
