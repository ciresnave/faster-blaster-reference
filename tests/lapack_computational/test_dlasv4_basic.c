/* Test for dlasv4_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasv4_(double *d1, double *d2, double *d3, double *d4, double *rtol1, double *rtol2, double *sigma, double *theta, double *cs, double *sn, int *info);

static void test_dlasv4_basic(void) {
    TEST_SUITE("dlasv4_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_d1[4] = {0.0};
    static double _buf_d2[4] = {0.0};
    static double _buf_d3[4] = {0.0};
    static double _buf_d4[4] = {0.0};
    static double _buf_rtol1[4] = {0.0};
    static double _buf_rtol2[4] = {0.0};
    static double _buf_sigma[4] = {0.0};
    static double _buf_theta[4] = {0.0};
    static double _buf_cs[4] = {0.0};
    static double _buf_sn[4] = {0.0};
    int _p_info = 0;
        dlasv4_(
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
        ASSERT_TRUE(1, "dlasv4_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasv4_basic();
    print_test_summary("dlasv4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
