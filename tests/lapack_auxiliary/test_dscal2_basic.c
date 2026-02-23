/* Test for dscal2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dscal2_(int *n, double *alpha, double *x, int *incx);

static void test_dscal2_basic(void) {
    TEST_SUITE("dscal2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_alpha[4] = {0.0};
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
        dscal2_(
        &_p_n,
        _buf_alpha,
        _buf_x,
        &_p_incx
    );
        ASSERT_TRUE(1, "dscal2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dscal2_basic();
    print_test_summary("dscal2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
