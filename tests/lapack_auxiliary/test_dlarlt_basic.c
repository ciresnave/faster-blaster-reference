/* Test for dlarlt_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarlt_(char *direct, char *storev, int *m, int *n, double *v, int *ldv, double *tau, double *c, int *ldc);

static void test_dlarlt_basic(void) {
    TEST_SUITE("dlarlt_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_direct = 'N';
    char _p_storev = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_v[4] = {0.0};
    int _p_ldv = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_c[4] = {0.0};
    int _p_ldc = 0;
        dlarlt_(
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
        ASSERT_TRUE(1, "dlarlt_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarlt_basic();
    print_test_summary("dlarlt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
