/* Test for dasum_batch_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dasum_batch_(int *n, double *x, int *incx, int *batch_size, double *sums);

static void test_dasum_batch_basic(void) {
    TEST_SUITE("dasum_batch_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
    int _p_batch_size = 0;
    static double _buf_sums[4] = {0.0};
        dasum_batch_(
        &_p_n,
        _buf_x,
        &_p_incx,
        &_p_batch_size,
        _buf_sums
    );
        ASSERT_TRUE(1, "dasum_batch_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dasum_batch_basic();
    print_test_summary("dasum_batch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
