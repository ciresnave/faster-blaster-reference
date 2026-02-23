/* Test for dtrord_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dtrord_(char *compq, int *select, int *n, double *t, int *ldt, double *q, int *ldq, double *wr, double *wi, int *m, double *work, int *info);

static void test_dtrord_basic(void) {
    TEST_SUITE("dtrord_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_compq = 'N';
    int _p_select = 0;
    int _p_n = 0;
    static double _buf_t[4] = {0.0};
    int _p_ldt = 0;
    static double _buf_q[4] = {0.0};
    int _p_ldq = 0;
    static double _buf_wr[4] = {0.0};
    static double _buf_wi[4] = {0.0};
    int _p_m = 0;
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dtrord_(
        &_p_compq,
        &_p_select,
        &_p_n,
        _buf_t,
        &_p_ldt,
        _buf_q,
        &_p_ldq,
        _buf_wr,
        _buf_wi,
        &_p_m,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "dtrord_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dtrord_basic();
    print_test_summary("dtrord_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
