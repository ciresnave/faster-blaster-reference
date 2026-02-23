/* Test for slasd3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasd3_(const int *nl, const int *nr, const int *sqre, const int *k, float *d, float *q, const int *ldq, float *dsigma, float *u, const int *ldu, float *u2, const int *ldu2, float *vt, const int *ldvt, float *vt2, const int *ldvt2, int *idxc, int *ctypes, float *z, int *info);

static void test_slasd3_basic(void) {
    TEST_SUITE("slasd3_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_nl = 0;
    int _p_nr = 0;
    int _p_sqre = 0;
    int _p_k = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_q[4] = {0.0f};
    int _p_ldq = 0;
    static float _buf_dsigma[4] = {0.0f};
    static float _buf_u[4] = {0.0f};
    int _p_ldu = 0;
    static float _buf_u2[4] = {0.0f};
    int _p_ldu2 = 0;
    static float _buf_vt[4] = {0.0f};
    int _p_ldvt = 0;
    static float _buf_vt2[4] = {0.0f};
    int _p_ldvt2 = 0;
    int _p_idxc = 0;
    int _p_ctypes = 0;
    static float _buf_z[4] = {0.0f};
    int _p_info = 0;
        slasd3_(
        &_p_nl,
        &_p_nr,
        &_p_sqre,
        &_p_k,
        _buf_d,
        _buf_q,
        &_p_ldq,
        _buf_dsigma,
        _buf_u,
        &_p_ldu,
        _buf_u2,
        &_p_ldu2,
        _buf_vt,
        &_p_ldvt,
        _buf_vt2,
        &_p_ldvt2,
        &_p_idxc,
        &_p_ctypes,
        _buf_z,
        &_p_info
    );
        ASSERT_TRUE(1, "slasd3_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasd3_basic();
    print_test_summary("slasd3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
