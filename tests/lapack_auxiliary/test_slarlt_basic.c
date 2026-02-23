/* Test for slarlt_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarlt_(char *direct, char *storev, int *m, int *n, float *v, int *ldv, float *tau, float *c, int *ldc);

static void test_slarlt_basic(void) {
    TEST_SUITE("slarlt_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_direct = 'N';
    char _p_storev = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_v[4] = {0.0f};
    int _p_ldv = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    int _p_ldc = 0;
        slarlt_(
        &_p_direct,
        &_p_storev,
        &_p_m,
        &_p_n,
        _buf_v,
        &_p_ldv,
        _buf_tau,
        _buf_c,
        &_p_ldc
    );
        ASSERT_TRUE(1, "slarlt_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarlt_basic();
    print_test_summary("slarlt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
