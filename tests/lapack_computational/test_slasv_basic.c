/* Test for slasv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasv_(int *n, float *d, float *e, float *u, int *ldu, float *v, int *ldv, float *cs, float *sn, int *info);

static void test_slasv_basic(void) {
    TEST_SUITE("slasv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_u[4] = {0.0f};
    int _p_ldu = 0;
    static float _buf_v[4] = {0.0f};
    int _p_ldv = 0;
    static float _buf_cs[4] = {0.0f};
    static float _buf_sn[4] = {0.0f};
    int _p_info = 0;
        slasv_(
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_u,
        &_p_ldu,
        _buf_v,
        &_p_ldv,
        _buf_cs,
        _buf_sn,
        &_p_info
    );
        ASSERT_TRUE(1, "slasv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasv_basic();
    print_test_summary("slasv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
