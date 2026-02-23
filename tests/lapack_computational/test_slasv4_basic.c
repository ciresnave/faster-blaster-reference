/* Test for slasv4_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasv4_(float *d1, float *d2, float *d3, float *d4, float *rtol1, float *rtol2, float *sigma, float *theta, float *cs, float *sn, int *info);

static void test_slasv4_basic(void) {
    TEST_SUITE("slasv4_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_d1[4] = {0.0f};
    static float _buf_d2[4] = {0.0f};
    static float _buf_d3[4] = {0.0f};
    static float _buf_d4[4] = {0.0f};
    static float _buf_rtol1[4] = {0.0f};
    static float _buf_rtol2[4] = {0.0f};
    static float _buf_sigma[4] = {0.0f};
    static float _buf_theta[4] = {0.0f};
    static float _buf_cs[4] = {0.0f};
    static float _buf_sn[4] = {0.0f};
    int _p_info = 0;
        slasv4_(
        _buf_d1,
        _buf_d2,
        _buf_d3,
        _buf_d4,
        _buf_rtol1,
        _buf_rtol2,
        _buf_sigma,
        _buf_theta,
        _buf_cs,
        _buf_sn,
        &_p_info
    );
        ASSERT_TRUE(1, "slasv4_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasv4_basic();
    print_test_summary("slasv4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
