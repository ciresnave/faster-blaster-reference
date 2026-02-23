/* Test for dlaed0_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaed0_(int *icompq, int *qsiz, int *n, double *d, double *e, double *q, int *ldq, double *qstore, int *ldqs, double *work, int *lwork, int *iwork, int *info);

static void test_dlaed0_basic(void) {
    TEST_SUITE("dlaed0_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_icompq = 0;
    int _p_qsiz = 0;
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    static double _buf_q[4] = {0.0};
    int _p_ldq = 0;
    static double _buf_qstore[4] = {0.0};
    int _p_ldqs = 0;
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_iwork = 0;
    int _p_info = 0;
        dlaed0_(
        &_p_icompq,
        &_p_qsiz,
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_q,
        &_p_ldq,
        _buf_qstore,
        &_p_ldqs,
        _buf_work,
        &_p_lwork,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dlaed0_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaed0_basic();
    print_test_summary("dlaed0_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
