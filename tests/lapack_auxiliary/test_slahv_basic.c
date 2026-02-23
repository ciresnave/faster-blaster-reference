/* Test for slahv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slahv_(int *n, float *x, float *tau, float *c, float *s);

static void test_slahv_basic(void) {
    TEST_SUITE("slahv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_x[4] = {0.0f};
    static float _buf_tau[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
        slahv_(
        &_p_n,
        _buf_x,
        _buf_tau,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "slahv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slahv_basic();
    print_test_summary("slahv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
