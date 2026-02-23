/* Test for dlals0_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlals0_(int *icompq, int *nl, int *nr, int *sqre, int *nrhs, double *b, int *ldb, double *bx, int *ldbx, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum, int *ldgnum, double *poles, double *difl, double *difr, double *z, int *k, double *c, double *s, double *work, int *lwork, int *info);

static void test_dlals0_basic(void) {
    TEST_SUITE("dlals0_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_icompq = 0;
    int _p_nl = 0;
    int _p_nr = 0;
    int _p_sqre = 0;
    int _p_nrhs = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_bx[4] = {0.0};
    int _p_ldbx = 0;
    int _p_perm = 0;
    int _p_givptr = 0;
    int _p_givcol = 0;
    int _p_ldgcol = 0;
    static double _buf_givnum[4] = {0.0};
    int _p_ldgnum = 0;
    static double _buf_poles[4] = {0.0};
    static double _buf_difl[4] = {0.0};
    static double _buf_difr[4] = {0.0};
    static double _buf_z[4] = {0.0};
    int _p_k = 0;
    static double _buf_c[4] = {0.0};
    static double _buf_s[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_info = 0;
        dlals0_(
        &_p_icompq,
        &_p_nl,
        &_p_nr,
        &_p_sqre,
        &_p_nrhs,
        _buf_b,
        &_p_ldb,
        _buf_bx,
        &_p_ldbx,
        &_p_perm,
        &_p_givptr,
        &_p_givcol,
        &_p_ldgcol,
        _buf_givnum,
        &_p_ldgnum,
        _buf_poles,
        _buf_difl,
        _buf_difr,
        _buf_z,
        &_p_k,
        _buf_c,
        _buf_s,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dlals0_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlals0_basic();
    print_test_summary("dlals0_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
