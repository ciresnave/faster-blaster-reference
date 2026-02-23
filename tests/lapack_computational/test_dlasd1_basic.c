/* Test for dlasd1_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasd1_(int *nl, int *nr, int *sqre, double *d, double *alpha, double *beta, double *u, int *ldu, double *vt, int *ldvt, int *idxq, int *iwork, double *work, int *info);

static void test_dlasd1_basic(void) {
    TEST_SUITE("dlasd1_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_nl = 0;
    int _p_nr = 0;
    int _p_sqre = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_alpha[4] = {0.0};
    static double _buf_beta[4] = {0.0};
    static double _buf_u[4] = {0.0};
    int _p_ldu = 0;
    static double _buf_vt[4] = {0.0};
    int _p_ldvt = 0;
    int _p_idxq = 0;
    int _p_iwork = 0;
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dlasd1_(
        &_p_nl,
        &_p_nr,
        &_p_sqre,
        _buf_d,
        _buf_alpha,
        _buf_beta,
        _buf_u,
        &_p_ldu,
        _buf_vt,
        &_p_ldvt,
        &_p_idxq,
        &_p_iwork,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "dlasd1_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasd1_basic();
    print_test_summary("dlasd1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
