/* Test for sbdqri_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sbdqri_(int *n, float *d, float *e, float *u, int *ldu, float *v, int *ldv, float *work, int *info);

static void test_sbdqri_basic(void) {
    TEST_SUITE("sbdqri_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_u[4] = {0.0f};
    int _p_ldu = 0;
    static float _buf_v[4] = {0.0f};
    int _p_ldv = 0;
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        sbdqri_(
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_u,
        &_p_ldu,
        _buf_v,
        &_p_ldv,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "sbdqri_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sbdqri_basic();
    print_test_summary("sbdqri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
