/* Test for slaed6_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaed6_(int *kniter, int *orgati, float *rho, float *d, float *z, float *finit, float *tau, int *info);

static void test_slaed6_basic(void) {
    TEST_SUITE("slaed6_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_kniter = 0;
    int _p_orgati = 0;
    static float _buf_rho[4] = {0.0f};
    static float _buf_d[4] = {0.0f};
    static float _buf_z[4] = {0.0f};
    static float _buf_finit[4] = {0.0f};
    static float _buf_tau[4] = {0.0f};
    int _p_info = 0;
        slaed6_(
        &_p_kniter,
        &_p_orgati,
        _buf_rho,
        _buf_d,
        _buf_z,
        _buf_finit,
        _buf_tau,
        &_p_info
    );
        ASSERT_TRUE(1, "slaed6_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaed6_basic();
    print_test_summary("slaed6_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
