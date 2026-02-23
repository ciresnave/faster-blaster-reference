/* Test for slarlk_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarlk_(int *n, int *k, float *a, int *lda, float *l, int *ldl, float *u, int *ldu, float *tau, float *c, float *s, float *work);

static void test_slarlk_basic(void) {
    TEST_SUITE("slarlk_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_k = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_l[4] = {0.0f};
    int _p_ldl = 0;
    static float _buf_u[4] = {0.0f};
    int _p_ldu = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
        slarlk_(
        &_p_n,
        &_p_k,
        _buf_a,
        &_p_lda,
        _buf_l,
        &_p_ldl,
        _buf_u,
        &_p_ldu,
        _buf_tau,
        _buf_c,
        _buf_s,
        _buf_work
    );
        ASSERT_TRUE(1, "slarlk_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarlk_basic();
    print_test_summary("slarlk_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
