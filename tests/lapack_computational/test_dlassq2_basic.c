/* Test for dlassq2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlassq2_(int *n, double *x, int *incx, double *scale, double *sumsq);

static void test_dlassq2_basic(void) {
    TEST_SUITE("dlassq2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
    static double _buf_scale[4] = {0.0};
    static double _buf_sumsq[4] = {0.0};
        dlassq2_(
        &_p_n,
        _buf_x,
        &_p_incx,
        _buf_scale,
        _buf_sumsq
    );
        ASSERT_TRUE(1, "dlassq2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlassq2_basic();
    print_test_summary("dlassq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
