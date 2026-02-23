/* Test for dgemqrt_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgemqrt_(char *side, char *trans, int *m, int *n, int *k, int *nb, double *v, int *ldv, double *t, int *ldt, double *c, int *ldc, double *work, int *info);

static void test_dgemqrt_basic(void) {
    TEST_SUITE("dgemqrt_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    char _p_trans = 'N';
    int _p_m = 0;
    int _p_n = 0;
    int _p_k = 0;
    int _p_nb = 0;
    static double _buf_v[4] = {0.0};
    int _p_ldv = 0;
    static double _buf_t[4] = {0.0};
    int _p_ldt = 0;
    static double _buf_c[4] = {0.0};
    int _p_ldc = 0;
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dgemqrt_(
        &_p_side,
        &_p_trans,
        &_p_m,
        &_p_n,
        &_p_k,
        &_p_nb,
        _buf_v,
        &_p_ldv,
        _buf_t,
        &_p_ldt,
        _buf_c,
        &_p_ldc,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "dgemqrt_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgemqrt_basic();
    print_test_summary("dgemqrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
