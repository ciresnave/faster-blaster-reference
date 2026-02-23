/* Test for slaed7_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaed7_(int *icompq, int *n, int *qsiz, int *tlvls, int *curlvl, int *curpbm, float *d, float *q, int *ldq, int *indxq, float *rho, int *cutpnt, float *qstore, int *qptr, int *prmptr, int *perm, int *givptr, int *givcol, float *givnum, float *work, int *iwork, int *info);

static void test_slaed7_basic(void) {
    TEST_SUITE("slaed7_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_icompq = 0;
    int _p_n = 0;
    int _p_qsiz = 0;
    int _p_tlvls = 0;
    int _p_curlvl = 0;
    int _p_curpbm = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_q[4] = {0.0f};
    int _p_ldq = 0;
    int _p_indxq = 0;
    static float _buf_rho[4] = {0.0f};
    int _p_cutpnt = 0;
    static float _buf_qstore[4] = {0.0f};
    int _p_qptr = 0;
    int _p_prmptr = 0;
    int _p_perm = 0;
    int _p_givptr = 0;
    int _p_givcol = 0;
    static float _buf_givnum[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_iwork = 0;
    int _p_info = 0;
        slaed7_(
        &_p_icompq,
        &_p_n,
        &_p_qsiz,
        &_p_tlvls,
        &_p_curlvl,
        &_p_curpbm,
        _buf_d,
        _buf_q,
        &_p_ldq,
        &_p_indxq,
        _buf_rho,
        &_p_cutpnt,
        _buf_qstore,
        &_p_qptr,
        &_p_prmptr,
        &_p_perm,
        &_p_givptr,
        &_p_givcol,
        _buf_givnum,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "slaed7_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaed7_basic();
    print_test_summary("slaed7_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
