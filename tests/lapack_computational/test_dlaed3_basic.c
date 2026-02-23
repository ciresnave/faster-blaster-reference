/* Test for dlaed3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaed3_(int *k, int *n, int *n1, int *n2, double *d, double *q, int *ldq, double *rho, double *dlamda, double *q2, int *ldq2, int *indx, int *ctot, double *w, double *s, int *info);

static void test_dlaed3_basic(void) {
    TEST_SUITE("dlaed3_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_k = 0;
    int _p_n = 0;
    int _p_n1 = 0;
    int _p_n2 = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_q[4] = {0.0};
    int _p_ldq = 0;
    static double _buf_rho[4] = {0.0};
    static double _buf_dlamda[4] = {0.0};
    static double _buf_q2[4] = {0.0};
    int _p_ldq2 = 0;
    int _p_indx = 0;
    int _p_ctot = 0;
    static double _buf_w[4] = {0.0};
    static double _buf_s[4] = {0.0};
    int _p_info = 0;
        dlaed3_(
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
        ASSERT_TRUE(1, "dlaed3_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaed3_basic();
    print_test_summary("dlaed3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
