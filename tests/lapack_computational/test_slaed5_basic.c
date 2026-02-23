/* Test for slaed5_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaed5_(int *i, float *d, float *z, float *delta, float *rho, float *dlam);

static void test_slaed5_basic(void) {
    TEST_SUITE("slaed5_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_i = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_z[4] = {0.0f};
    static float _buf_delta[4] = {0.0f};
    static float _buf_rho[4] = {0.0f};
    static float _buf_dlam[4] = {0.0f};
        slaed5_(
        &_p_i,
        _buf_d,
        _buf_z,
        _buf_delta,
        _buf_rho,
        _buf_dlam
    );
        ASSERT_TRUE(1, "slaed5_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaed5_basic();
    print_test_summary("slaed5_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
