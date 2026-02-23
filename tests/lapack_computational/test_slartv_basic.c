/* Test for slartv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slartv_(const int *n, float *x, const int *incx, float *y, const int *incy, const float *c, const int *incc, const float *s, const int *incs);

static void test_slartv_basic(void) {
    TEST_SUITE("slartv_ basic");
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
        slartv_(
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
        ASSERT_TRUE(1, "slartv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slartv_basic();
    print_test_summary("slartv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
