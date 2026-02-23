/* Test for sconvt_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sconvt_(int *n, float *x, int *incx, float *h, int *inch, float *y, int *incy, int *info);

static void test_sconvt_basic(void) {
    TEST_SUITE("sconvt_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
    static float _buf_h[4] = {0.0f};
    int _p_inch = 0;
    static float _buf_y[4] = {0.0f};
    int _p_incy = 0;
    int _p_info = 0;
        sconvt_(
        &_p_n,
        _buf_x,
        &_p_incx,
        _buf_h,
        &_p_inch,
        _buf_y,
        &_p_incy,
        &_p_info
    );
        ASSERT_TRUE(1, "sconvt_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sconvt_basic();
    print_test_summary("sconvt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
