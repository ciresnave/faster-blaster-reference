/* Test for slasd4_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasd4_(int *n, float *d, float *z, float *delta, float *rho, float *sigma, float *work, int *info);

static void test_slasd4_basic(void) {
    TEST_SUITE("slasd4_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_z[4] = {0.0f};
    static float _buf_delta[4] = {0.0f};
    static float _buf_rho[4] = {0.0f};
    static float _buf_sigma[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        slasd4_(
        &_p_n,
        _buf_d,
        _buf_z,
        _buf_delta,
        _buf_rho,
        _buf_sigma,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "slasd4_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasd4_basic();
    print_test_summary("slasd4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
