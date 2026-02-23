/* Test for dmlh_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dmlh_(int *m, int *n, double *tau, double *v, int *ldv, double *c, int *ldc, double *work);

static void test_dmlh_basic(void) {
    TEST_SUITE("dmlh_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_v[4] = {0.0};
    int _p_ldv = 0;
    static double _buf_c[4] = {0.0};
    int _p_ldc = 0;
    static double _buf_work[4] = {0.0};
        dmlh_(
        &_p_m,
        &_p_n,
        _buf_tau,
        _buf_v,
        &_p_ldv,
        _buf_c,
        &_p_ldc,
        _buf_work
    );
        ASSERT_TRUE(1, "dmlh_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dmlh_basic();
    print_test_summary("dmlh_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
