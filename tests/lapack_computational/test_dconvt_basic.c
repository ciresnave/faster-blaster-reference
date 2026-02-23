/* Test for dconvt_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dconvt_(int *n, double *x, int *incx, double *h, int *inch, double *y, int *incy, int *info);

static void test_dconvt_basic(void) {
    TEST_SUITE("dconvt_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
    static double _buf_h[4] = {0.0};
    int _p_inch = 0;
    static double _buf_y[4] = {0.0};
    int _p_incy = 0;
    int _p_info = 0;
        dconvt_(
        &_p_n,
        _buf_x,
        &_p_incx,
        _buf_h,
        &_p_inch,
        _buf_y,
        &_p_incy,
        &_p_info
    );
        ASSERT_TRUE(1, "dconvt_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dconvt_basic();
    print_test_summary("dconvt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
