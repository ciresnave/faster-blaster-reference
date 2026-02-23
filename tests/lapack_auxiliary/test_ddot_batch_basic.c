/* Test for ddot_batch_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ddot_batch_(int *n, double *x, int *incx, int *stride_x, double *y, int *incy, int *stride_y, double *dot, int *batch_size, int *info);

static void test_ddot_batch_basic(void) {
    TEST_SUITE("ddot_batch_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
    int _p_stride_x = 0;
    static double _buf_y[4] = {0.0};
    int _p_incy = 0;
    int _p_stride_y = 0;
    static double _buf_dot[4] = {0.0};
    int _p_batch_size = 0;
    int _p_info = 0;
        ddot_batch_(
        &_p_n,
        _buf_x,
        &_p_incx,
        &_p_stride_x,
        _buf_y,
        &_p_incy,
        &_p_stride_y,
        _buf_dot,
        &_p_batch_size,
        &_p_info
    );
        ASSERT_TRUE(1, "ddot_batch_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ddot_batch_basic();
    print_test_summary("ddot_batch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
