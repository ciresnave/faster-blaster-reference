/* Test for dlarp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarp_(int *j, double *v, int *incv, double *x, int *incx, double *c, double *s);

static void test_dlarp_basic(void) {
    TEST_SUITE("dlarp_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_j = 0;
    static double _buf_v[4] = {0.0};
    int _p_incv = 0;
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
    static double _buf_c[4] = {0.0};
    static double _buf_s[4] = {0.0};
        dlarp_(
        &_p_j,
        _buf_v,
        &_p_incv,
        _buf_x,
        &_p_incx,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "dlarp_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarp_basic();
    print_test_summary("dlarp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
