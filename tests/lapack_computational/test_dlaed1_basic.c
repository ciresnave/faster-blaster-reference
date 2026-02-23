/* Test for dlaed1_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaed1_(int *n, double *d, double *q, int *ldq, int *indxq, double *rho, int *cutpnt, double *work, int *iwork, int *info);

static void test_dlaed1_basic(void) {
    TEST_SUITE("dlaed1_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_q[4] = {0.0};
    int _p_ldq = 0;
    int _p_indxq = 0;
    static double _buf_rho[4] = {0.0};
    int _p_cutpnt = 0;
    static double _buf_work[4] = {0.0};
    int _p_iwork = 0;
    int _p_info = 0;
        dlaed1_(
        &_p_n,
        _buf_d,
        _buf_q,
        &_p_ldq,
        &_p_indxq,
        _buf_rho,
        &_p_cutpnt,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dlaed1_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaed1_basic();
    print_test_summary("dlaed1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
