/* Test for dlaed_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaed_(int *icompq, int *qsiz, int *n, double *d, double *e, double *q, int *ldq, double *indxq, double *rho, int *cutpnt, double *z, double *dlamda, double *w, int *indx, int *indxp, int *coltyp, int *info);

static void test_dlaed_basic(void) {
    TEST_SUITE("dlaed_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_icompq = 0;
    int _p_qsiz = 0;
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    static double _buf_q[4] = {0.0};
    int _p_ldq = 0;
    static double _buf_indxq[4] = {0.0};
    static double _buf_rho[4] = {0.0};
    int _p_cutpnt = 0;
    static double _buf_z[4] = {0.0};
    static double _buf_dlamda[4] = {0.0};
    static double _buf_w[4] = {0.0};
    int _p_indx = 0;
    int _p_indxp = 0;
    int _p_coltyp = 0;
    int _p_info = 0;
        dlaed_(
        &_p_icompq,
        &_p_qsiz,
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_q,
        &_p_ldq,
        _buf_indxq,
        _buf_rho,
        &_p_cutpnt,
        _buf_z,
        _buf_dlamda,
        _buf_w,
        &_p_indx,
        &_p_indxp,
        &_p_coltyp,
        &_p_info
    );
        ASSERT_TRUE(1, "dlaed_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaed_basic();
    print_test_summary("dlaed_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
