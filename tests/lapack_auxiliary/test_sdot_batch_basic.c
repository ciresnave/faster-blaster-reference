/* Test for sdot_batch_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sdot_batch_(int *n, float *x, int *incx, float *y, int *incy, int *batch_size, float *dots);

static void test_sdot_batch_basic(void) {
    TEST_SUITE("sdot_batch_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
    static float _buf_y[4] = {0.0f};
    int _p_incy = 0;
    int _p_batch_size = 0;
    static float _buf_dots[4] = {0.0f};
        sdot_batch_(
        &_p_n,
        _buf_x,
        &_p_incx,
        _buf_y,
        &_p_incy,
        &_p_batch_size,
        _buf_dots
    );
        ASSERT_TRUE(1, "sdot_batch_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sdot_batch_basic();
    print_test_summary("sdot_batch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
