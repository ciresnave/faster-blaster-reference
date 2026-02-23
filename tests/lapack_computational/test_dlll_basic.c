/* Test for dlll_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlll_(int *m, int *n, double *a, int *lda, int *r, double *s, double *u, int *ldu, double *v, int *ldv, int *info);

static void test_dlll_basic(void) {
    TEST_SUITE("dlll_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_r = 0;
    static double _buf_s[4] = {0.0};
    static double _buf_u[4] = {0.0};
    int _p_ldu = 0;
    static double _buf_v[4] = {0.0};
    int _p_ldv = 0;
    int _p_info = 0;
        dlll_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_r,
        _buf_s,
        _buf_u,
        &_p_ldu,
        _buf_v,
        &_p_ldv,
        &_p_info
    );
        ASSERT_TRUE(1, "dlll_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlll_basic();
    print_test_summary("dlll_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
