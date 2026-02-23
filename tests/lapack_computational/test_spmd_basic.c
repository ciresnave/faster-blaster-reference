/* Test for spmd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void spmd_(int *n, float *x, int *incx, float *y, int *incy, float *dist, int *info);

static void test_spmd_basic(void) {
    TEST_SUITE("spmd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
    static float _buf_y[4] = {0.0f};
    int _p_incy = 0;
    static float _buf_dist[4] = {0.0f};
    int _p_info = 0;
        spmd_(
        &_p_n,
        _buf_x,
        &_p_incx,
        _buf_y,
        &_p_incy,
        _buf_dist,
        &_p_info
    );
        ASSERT_TRUE(1, "spmd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_spmd_basic();
    print_test_summary("spmd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
