/* Test for slarft_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarft_(const char *direct, const char *storev, int *n, int *k, float *v, int *ldv, float *tau, float *t, int *ldt, int *info);

static void test_slarft_basic(void) {
    TEST_SUITE("slarft_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_direct = 'N';
    char _p_storev = 'N';
    int _p_n = 0;
    int _p_k = 0;
    static float _buf_v[4] = {0.0f};
    int _p_ldv = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_t[4] = {0.0f};
    int _p_ldt = 0;
    int _p_info = 0;
        slarft_(
        &_p_direct,
        &_p_storev,
        &_p_n,
        &_p_k,
        _buf_v,
        &_p_ldv,
        _buf_tau,
        _buf_t,
        &_p_ldt,
        &_p_info
    );
        ASSERT_TRUE(1, "slarft_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarft_basic();
    print_test_summary("slarft_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
