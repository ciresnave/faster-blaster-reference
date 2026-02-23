/* Test for dlarrw_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarrw_(int *n, double *d, double *l, double *ld2, int *m, double *w, double *werr, int *info);

static void test_dlarrw_basic(void) {
    TEST_SUITE("dlarrw_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_l[4] = {0.0};
    static double _buf_ld2[4] = {0.0};
    int _p_m = 0;
    static double _buf_w[4] = {0.0};
    static double _buf_werr[4] = {0.0};
    int _p_info = 0;
        dlarrw_(
        &_p_n,
        _buf_d,
        _buf_l,
        _buf_ld2,
        &_p_m,
        _buf_w,
        _buf_werr,
        &_p_info
    );
        ASSERT_TRUE(1, "dlarrw_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarrw_basic();
    print_test_summary("dlarrw_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
