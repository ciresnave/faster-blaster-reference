/* Test for dlarfp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarfp_(int *n, double *alpha, double *x, int *incx, double *tau);

static void test_dlarfp_basic(void) {
    TEST_SUITE("dlarfp_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_alpha[4] = {0.0};
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
    static double _buf_tau[4] = {0.0};
        dlarfp_(
        &_p_n,
        _buf_alpha,
        _buf_x,
        &_p_incx,
        _buf_tau
    );
        ASSERT_TRUE(1, "dlarfp_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarfp_basic();
    print_test_summary("dlarfp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
