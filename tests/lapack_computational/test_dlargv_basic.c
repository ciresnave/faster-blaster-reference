/* Test for dlargv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlargv_(const int *n, double *x, const int *incx, double *y, const int *incy, double *c, const int *incc, double *s, const int *incs);

static void test_dlargv_basic(void) {
    TEST_SUITE("dlargv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
    static double _buf_y[4] = {0.0};
    int _p_incy = 0;
    static double _buf_c[4] = {0.0};
    int _p_incc = 0;
    static double _buf_s[4] = {0.0};
    int _p_incs = 0;
        dlargv_(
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
        ASSERT_TRUE(1, "dlargv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlargv_basic();
    print_test_summary("dlargv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
