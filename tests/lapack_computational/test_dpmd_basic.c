/* Test for dpmd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dpmd_(int *n, double *x, int *incx, double *y, int *incy, double *dist, int *info);

static void test_dpmd_basic(void) {
    TEST_SUITE("dpmd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
    static double _buf_y[4] = {0.0};
    int _p_incy = 0;
    static double _buf_dist[4] = {0.0};
    int _p_info = 0;
        dpmd_(
        &_p_n,
        _buf_x,
        &_p_incx,
        _buf_y,
        &_p_incy,
        _buf_dist,
        &_p_info
    );
        ASSERT_TRUE(1, "dpmd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dpmd_basic();
    print_test_summary("dpmd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
