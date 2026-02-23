/* Test for slasdx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasdx_(int *icompq, int *nl, int *nr, int *sqre, float *d, float *z, float *deltak, float *delta, float *rho, int *nk, float *z2, float *work, int *info);

static void test_slasdx_basic(void) {
    TEST_SUITE("slasdx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_icompq = 0;
    int _p_nl = 0;
    int _p_nr = 0;
    int _p_sqre = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_z[4] = {0.0f};
    static float _buf_deltak[4] = {0.0f};
    static float _buf_delta[4] = {0.0f};
    static float _buf_rho[4] = {0.0f};
    int _p_nk = 0;
    static float _buf_z2[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        slasdx_(
        &_p_icompq,
        &_p_nl,
        &_p_nr,
        &_p_sqre,
        _buf_d,
        _buf_z,
        _buf_deltak,
        _buf_delta,
        _buf_rho,
        &_p_nk,
        _buf_z2,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "slasdx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasdx_basic();
    print_test_summary("slasdx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
