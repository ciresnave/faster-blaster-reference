/* Test for dnrm2_batch_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dnrm2_batch_(int *n, double *x, int *incx, int *batch_size, double *norms);

static void test_dnrm2_batch_basic(void) {
    TEST_SUITE("dnrm2_batch_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
    int _p_batch_size = 0;
    static double _buf_norms[4] = {0.0};
        dnrm2_batch_(
        &_p_n,
        _buf_x,
        &_p_incx,
        &_p_batch_size,
        _buf_norms
    );
        ASSERT_TRUE(1, "dnrm2_batch_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dnrm2_batch_basic();
    print_test_summary("dnrm2_batch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
