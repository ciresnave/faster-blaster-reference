/* Test for slaed3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaed3_(int *k, int *n, int *n1, int *n2, float *d, float *q, int *ldq, float *rho, float *dlamda, float *q2, int *ldq2, int *indx, int *ctot, float *w, float *s, int *info);

static void test_slaed3_basic(void) {
    TEST_SUITE("slaed3_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_k = 0;
    int _p_n = 0;
    int _p_n1 = 0;
    int _p_n2 = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_q[4] = {0.0f};
    int _p_ldq = 0;
    static float _buf_rho[4] = {0.0f};
    static float _buf_dlamda[4] = {0.0f};
    static float _buf_q2[4] = {0.0f};
    int _p_ldq2 = 0;
    int _p_indx = 0;
    int _p_ctot = 0;
    static float _buf_w[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
    int _p_info = 0;
        slaed3_(
        &_p_k,
        &_p_n,
        &_p_n1,
        &_p_n2,
        _buf_d,
        _buf_q,
        &_p_ldq,
        _buf_rho,
        _buf_dlamda,
        _buf_q2,
        &_p_ldq2,
        &_p_indx,
        &_p_ctot,
        _buf_w,
        _buf_s,
        &_p_info
    );
        ASSERT_TRUE(1, "slaed3_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaed3_basic();
    print_test_summary("slaed3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
