/* Test for sgrowf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgrowf_(int *n, float *x, int *incx, float *y, int *incy, float *growth);

static void test_sgrowf_basic(void) {
    TEST_SUITE("sgrowf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
    static float _buf_y[4] = {0.0f};
    int _p_incy = 0;
    static float _buf_growth[4] = {0.0f};
        sgrowf_(
        &_p_n,
        _buf_x,
        &_p_incx,
        _buf_y,
        &_p_incy,
        _buf_growth
    );
        ASSERT_TRUE(1, "sgrowf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgrowf_basic();
    print_test_summary("sgrowf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
