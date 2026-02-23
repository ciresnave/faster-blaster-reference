/* Test for dlasd0_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasd0_(const int *n, const int *sqre, double *d, const double *e, double *u, const int *ldu, double *vt, const int *ldvt, const int *smlsiz, int *iwork, double *work, int *info);

static void test_dlasd0_basic(void) {
    TEST_SUITE("dlasd0_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_sqre = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    static double _buf_u[4] = {0.0};
    int _p_ldu = 0;
    static double _buf_vt[4] = {0.0};
    int _p_ldvt = 0;
    int _p_smlsiz = 0;
    int _p_iwork = 0;
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dlasd0_(
        &_p_n,
        &_p_sqre,
        _buf_d,
        _buf_e,
        _buf_u,
        &_p_ldu,
        _buf_vt,
        &_p_ldvt,
        &_p_smlsiz,
        &_p_iwork,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "dlasd0_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasd0_basic();
    print_test_summary("dlasd0_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
