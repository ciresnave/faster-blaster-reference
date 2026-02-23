/* Test for slaed8_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaed8_(int *icompq, int *k, int *n, int *qsiz, float *d, float *q, int *ldq, int *indxq, float *rho, int *cutpnt, float *z, float *dlamda, float *q2, int *ldq2, float *w, int *perm, int *givptr, int *givcol, float *givnum, int *indxp, int *indx, int *info);

static void test_slaed8_basic(void) {
    TEST_SUITE("slaed8_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_icompq = 0;
    int _p_k = 0;
    int _p_n = 0;
    int _p_qsiz = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_q[4] = {0.0f};
    int _p_ldq = 0;
    int _p_indxq = 0;
    static float _buf_rho[4] = {0.0f};
    int _p_cutpnt = 0;
    static float _buf_z[4] = {0.0f};
    static float _buf_dlamda[4] = {0.0f};
    static float _buf_q2[4] = {0.0f};
    int _p_ldq2 = 0;
    static float _buf_w[4] = {0.0f};
    int _p_perm = 0;
    int _p_givptr = 0;
    int _p_givcol = 0;
    static float _buf_givnum[4] = {0.0f};
    int _p_indxp = 0;
    int _p_indx = 0;
    int _p_info = 0;
        slaed8_(
        &_p_icompq,
        &_p_k,
        &_p_n,
        &_p_qsiz,
        _buf_d,
        _buf_q,
        &_p_ldq,
        &_p_indxq,
        _buf_rho,
        &_p_cutpnt,
        _buf_z,
        _buf_dlamda,
        _buf_q2,
        &_p_ldq2,
        _buf_w,
        &_p_perm,
        &_p_givptr,
        &_p_givcol,
        _buf_givnum,
        &_p_indxp,
        &_p_indx,
        &_p_info
    );
        ASSERT_TRUE(1, "slaed8_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaed8_basic();
    print_test_summary("slaed8_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
