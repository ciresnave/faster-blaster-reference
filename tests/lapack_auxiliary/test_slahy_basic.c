/* Test for slahy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slahy_(int *n, float *tau, float *c, float *x, int *ldx, float *h, int *ldh, int *info);

static void test_slahy_basic(void) {
    TEST_SUITE("slahy_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_x[4] = {0.0f};
    int _p_ldx = 0;
    static float _buf_h[4] = {0.0f};
    int _p_ldh = 0;
    int _p_info = 0;
        slahy_(
        &_p_n,
        _buf_tau,
        _buf_c,
        _buf_x,
        &_p_ldx,
        _buf_h,
        &_p_ldh,
        &_p_info
    );
        ASSERT_TRUE(1, "slahy_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slahy_basic();
    print_test_summary("slahy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
