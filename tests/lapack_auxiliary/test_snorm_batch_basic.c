/* Test for snorm_batch_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void snorm_batch_(int *n, float *x, int *incx, int *batch_size, float *norms);

static void test_snorm_batch_basic(void) {
    TEST_SUITE("snorm_batch_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
    int _p_batch_size = 0;
    static float _buf_norms[4] = {0.0f};
        snorm_batch_(
        &_p_n,
        _buf_x,
        &_p_incx,
        &_p_batch_size,
        _buf_norms
    );
        ASSERT_TRUE(1, "snorm_batch_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_snorm_batch_basic();
    print_test_summary("snorm_batch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
