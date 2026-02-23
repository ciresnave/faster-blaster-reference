/* Test for dlaed2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaed2_(int *k, int *n, int *n1, double *d, double *q, int *ldq, int *indxq, double *rho, double *z, double *dlamda, double *w, int *indx, int *indxc, int *indxp, int *coltyp, int *info);

static void test_dlaed2_basic(void) {
    TEST_SUITE("dlaed2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_k = 0;
    int _p_n = 0;
    int _p_n1 = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_q[4] = {0.0};
    int _p_ldq = 0;
    int _p_indxq = 0;
    static double _buf_rho[4] = {0.0};
    static double _buf_z[4] = {0.0};
    static double _buf_dlamda[4] = {0.0};
    static double _buf_w[4] = {0.0};
    int _p_indx = 0;
    int _p_indxc = 0;
    int _p_indxp = 0;
    int _p_coltyp = 0;
    int _p_info = 0;
        dlaed2_(
        &_p_k,
        &_p_n,
        &_p_n1,
        _buf_d,
        _buf_q,
        &_p_ldq,
        &_p_indxq,
        _buf_rho,
        _buf_z,
        _buf_dlamda,
        _buf_w,
        &_p_indx,
        &_p_indxc,
        &_p_indxp,
        &_p_coltyp,
        &_p_info
    );
        ASSERT_TRUE(1, "dlaed2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaed2_basic();
    print_test_summary("dlaed2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
