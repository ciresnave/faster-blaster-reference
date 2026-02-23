/* Test for sscal2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sscal2_(int *n, float *alpha, float *x, int *incx);

static void test_sscal2_basic(void) {
    TEST_SUITE("sscal2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_alpha[4] = {0.0f};
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
        sscal2_(
        &_p_n,
        _buf_alpha,
        _buf_x,
        &_p_incx
    );
        ASSERT_TRUE(1, "sscal2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sscal2_basic();
    print_test_summary("sscal2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
