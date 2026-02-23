/* Test for slargv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slargv_(const int *n, float *x, const int *incx, float *y, const int *incy, float *c, const int *incc, float *s, const int *incs);

static void test_slargv_basic(void) {
    TEST_SUITE("slargv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
    static float _buf_y[4] = {0.0f};
    int _p_incy = 0;
    static float _buf_c[4] = {0.0f};
    int _p_incc = 0;
    static float _buf_s[4] = {0.0f};
    int _p_incs = 0;
        slargv_(
        &_p_n,
        _buf_x,
        &_p_incx,
        _buf_y,
        &_p_incy,
        _buf_c,
        &_p_incc,
        _buf_s,
        &_p_incs
    );
        ASSERT_TRUE(1, "slargv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slargv_basic();
    print_test_summary("slargv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
