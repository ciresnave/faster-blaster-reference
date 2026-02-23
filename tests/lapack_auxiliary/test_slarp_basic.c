/* Test for slarp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarp_(int *j, float *v, int *incv, float *x, int *incx, float *c, float *s);

static void test_slarp_basic(void) {
    TEST_SUITE("slarp_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_j = 0;
    static float _buf_v[4] = {0.0f};
    int _p_incv = 0;
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
        slarp_(
        &_p_j,
        _buf_v,
        &_p_incv,
        _buf_x,
        &_p_incx,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "slarp_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarp_basic();
    print_test_summary("slarp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
