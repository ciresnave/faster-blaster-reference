/* Test for dlahs_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlahs_(char *side, char *trans, int *m, int *n, double *h, int *ldh, double *tau, double *c, int *ldc, int *info);

static void test_dlahs_basic(void) {
    TEST_SUITE("dlahs_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    char _p_trans = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_h[4] = {0.0};
    int _p_ldh = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_c[4] = {0.0};
    int _p_ldc = 0;
    int _p_info = 0;
        dlahs_(
        &_p_side,
        &_p_trans,
        &_p_m,
        &_p_n,
        _buf_h,
        &_p_ldh,
        _buf_tau,
        _buf_c,
        &_p_ldc,
        &_p_info
    );
        ASSERT_TRUE(1, "dlahs_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlahs_basic();
    print_test_summary("dlahs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
