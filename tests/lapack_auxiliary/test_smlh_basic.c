/* Test for smlh_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void smlh_(int *m, int *n, float *tau, float *v, int *ldv, float *c, int *ldc, float *work);

static void test_smlh_basic(void) {
    TEST_SUITE("smlh_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_v[4] = {0.0f};
    int _p_ldv = 0;
    static float _buf_c[4] = {0.0f};
    int _p_ldc = 0;
    static float _buf_work[4] = {0.0f};
        smlh_(
        &_p_m,
        &_p_n,
        _buf_tau,
        _buf_v,
        &_p_ldv,
        _buf_c,
        &_p_ldc,
        _buf_work
    );
        ASSERT_TRUE(1, "smlh_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_smlh_basic();
    print_test_summary("smlh_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
