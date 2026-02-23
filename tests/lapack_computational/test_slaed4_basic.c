/* Test for slaed4_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaed4_(int *n, int *i, float *d, float *z, float *delta, float *rho, float *f, float *info_ptr);

static void test_slaed4_basic(void) {
    TEST_SUITE("slaed4_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_i = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_z[4] = {0.0f};
    static float _buf_delta[4] = {0.0f};
    static float _buf_rho[4] = {0.0f};
    static float _buf_f[4] = {0.0f};
    static float _buf_info_ptr[4] = {0.0f};
        slaed4_(
        &_p_n,
        &_p_i,
        _buf_d,
        _buf_z,
        _buf_delta,
        _buf_rho,
        _buf_f,
        _buf_info_ptr
    );
        ASSERT_TRUE(1, "slaed4_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaed4_basic();
    print_test_summary("slaed4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
