/* Test for dlalsa2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlalsa2_(int *icompq, int *smlsiz, int *n, int *nrhs, double *b, int *ldb, double *bx, int *ldbx, double *u, int *ldu, double *vt, int *k, double *difl, double *difr, double *z, double *poles, int *givptr, int *givcol, int *ldgcol, int *perm, double *givnum, double *c, double *s, double *work, int *lwork, int *iwork, int *info);

static void test_dlalsa2_basic(void) {
    TEST_SUITE("dlalsa2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_icompq = 0;
    int _p_smlsiz = 0;
    int _p_n = 0;
    int _p_nrhs = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_bx[4] = {0.0};
    int _p_ldbx = 0;
    static double _buf_u[4] = {0.0};
    int _p_ldu = 0;
    static double _buf_vt[4] = {0.0};
    int _p_k = 0;
    static double _buf_difl[4] = {0.0};
    static double _buf_difr[4] = {0.0};
    static double _buf_z[4] = {0.0};
    static double _buf_poles[4] = {0.0};
    int _p_givptr = 0;
    int _p_givcol = 0;
    int _p_ldgcol = 0;
    int _p_perm = 0;
    static double _buf_givnum[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_s[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_iwork = 0;
    int _p_info = 0;
        dlalsa2_(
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
        ASSERT_TRUE(1, "dlalsa2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlalsa2_basic();
    print_test_summary("dlalsa2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
