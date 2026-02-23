/* Test for slalsa2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slalsa2_(int *icompq, int *smlsiz, int *n, int *nrhs, float *b, int *ldb, float *bx, int *ldbx, float *u, int *ldu, float *vt, int *k, float *difl, float *difr, float *z, float *poles, int *givptr, int *givcol, int *ldgcol, int *perm, float *givnum, float *c, float *s, float *work, int *lwork, int *iwork, int *info);

static void test_slalsa2_basic(void) {
    TEST_SUITE("slalsa2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_icompq = 0;
    int _p_smlsiz = 0;
    int _p_n = 0;
    int _p_nrhs = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    static float _buf_bx[4] = {0.0f};
    int _p_ldbx = 0;
    static float _buf_u[4] = {0.0f};
    int _p_ldu = 0;
    static float _buf_vt[4] = {0.0f};
    int _p_k = 0;
    static float _buf_difl[4] = {0.0f};
    static float _buf_difr[4] = {0.0f};
    static float _buf_z[4] = {0.0f};
    static float _buf_poles[4] = {0.0f};
    int _p_givptr = 0;
    int _p_givcol = 0;
    int _p_ldgcol = 0;
    int _p_perm = 0;
    static float _buf_givnum[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_iwork = 0;
    int _p_info = 0;
        slalsa2_(
        &_p_icompq,
        &_p_smlsiz,
        &_p_n,
        &_p_nrhs,
        _buf_b,
        &_p_ldb,
        _buf_bx,
        &_p_ldbx,
        _buf_u,
        &_p_ldu,
        _buf_vt,
        &_p_k,
        _buf_difl,
        _buf_difr,
        _buf_z,
        _buf_poles,
        &_p_givptr,
        &_p_givcol,
        &_p_ldgcol,
        &_p_perm,
        _buf_givnum,
        _buf_c,
        _buf_s,
        _buf_work,
        &_p_lwork,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "slalsa2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slalsa2_basic();
    print_test_summary("slalsa2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
