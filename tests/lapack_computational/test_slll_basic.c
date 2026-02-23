/* Test for slll_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slll_(int *m, int *n, float *a, int *lda, int *r, float *s, float *u, int *ldu, float *v, int *ldv, int *info);

static void test_slll_basic(void) {
    TEST_SUITE("slll_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_r = 0;
    static float _buf_s[4] = {0.0f};
    static float _buf_u[4] = {0.0f};
    int _p_ldu = 0;
    static float _buf_v[4] = {0.0f};
    int _p_ldv = 0;
    int _p_info = 0;
        slll_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_r,
        _buf_s,
        _buf_u,
        &_p_ldu,
        _buf_v,
        &_p_ldv,
        &_p_info
    );
        ASSERT_TRUE(1, "slll_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slll_basic();
    print_test_summary("slll_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
