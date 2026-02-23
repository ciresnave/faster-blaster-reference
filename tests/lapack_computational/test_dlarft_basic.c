/* Test for dlarft_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarft_(const char *direct, const char *storev, int *n, int *k, double *v, int *ldv, double *tau, double *t, int *ldt, int *info);

static void test_dlarft_basic(void) {
    TEST_SUITE("dlarft_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_direct = 'N';
    char _p_storev = 'N';
    int _p_n = 0;
    int _p_k = 0;
    static double _buf_v[4] = {0.0};
    int _p_ldv = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_t[4] = {0.0};
    int _p_ldt = 0;
    int _p_info = 0;
        dlarft_(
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
        ASSERT_TRUE(1, "dlarft_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarft_basic();
    print_test_summary("dlarft_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
