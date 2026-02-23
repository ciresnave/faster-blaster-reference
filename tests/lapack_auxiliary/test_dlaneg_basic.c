/* Test for dlaneg_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaneg_(int *n, double *d, double *lld, double *sigma, double *pivmin, int *r);

static void test_dlaneg_basic(void) {
    TEST_SUITE("dlaneg_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_lld[4] = {0.0};
    static double _buf_sigma[4] = {0.0};
    static double _buf_pivmin[4] = {0.0};
    int _p_r = 0;
        dlaneg_(
        &_p_n,
        _buf_d,
        _buf_lld,
        _buf_sigma,
        _buf_pivmin,
        &_p_r
    );
        ASSERT_TRUE(1, "dlaneg_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaneg_basic();
    print_test_summary("dlaneg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
