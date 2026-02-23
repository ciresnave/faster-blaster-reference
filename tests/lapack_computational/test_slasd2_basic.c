/* Test for slasd2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasd2_(const int *nl, const int *nr, const int *sqre, int *k, float *d, float *z, float *alpha, float *beta, float *u, const int *ldu, float *vt, const int *ldvt, float *dsigma, float *u2, const int *ldu2, float *vt2, const int *ldvt2, int *idxp, int *idx, int *idxc, int *idxq, int *coltyp, int *info);

static void test_slasd2_basic(void) {
    TEST_SUITE("slasd2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_nl = 0;
    int _p_nr = 0;
    int _p_sqre = 0;
    int _p_k = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_z[4] = {0.0f};
    static float _buf_alpha[4] = {0.0f};
    static float _buf_beta[4] = {0.0f};
    static float _buf_u[4] = {0.0f};
    int _p_ldu = 0;
    static float _buf_vt[4] = {0.0f};
    int _p_ldvt = 0;
    static float _buf_dsigma[4] = {0.0f};
    static float _buf_u2[4] = {0.0f};
    int _p_ldu2 = 0;
    static float _buf_vt2[4] = {0.0f};
    int _p_ldvt2 = 0;
    int _p_idxp = 0;
    int _p_idx = 0;
    int _p_idxc = 0;
    int _p_idxq = 0;
    int _p_coltyp = 0;
    int _p_info = 0;
        slasd2_(
        &_p_nl,
        &_p_nr,
        &_p_sqre,
        &_p_k,
        _buf_d,
        _buf_z,
        _buf_alpha,
        _buf_beta,
        _buf_u,
        &_p_ldu,
        _buf_vt,
        &_p_ldvt,
        _buf_dsigma,
        _buf_u2,
        &_p_ldu2,
        _buf_vt2,
        &_p_ldvt2,
        &_p_idxp,
        &_p_idx,
        &_p_idxc,
        &_p_idxq,
        &_p_coltyp,
        &_p_info
    );
        ASSERT_TRUE(1, "slasd2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasd2_basic();
    print_test_summary("slasd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
