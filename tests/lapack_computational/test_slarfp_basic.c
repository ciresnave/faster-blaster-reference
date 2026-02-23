/* Test for slarfp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarfp_(const int *n, float *alpha, float *x, const int *incx, float *tau);

static void test_slarfp_basic(void) {
    TEST_SUITE("slarfp_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_alpha[4] = {0.0f};
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
    static float _buf_tau[4] = {0.0f};
        slarfp_(
        &_p_n,
        _buf_alpha,
        _buf_x,
        &_p_incx,
        _buf_tau
    );
        ASSERT_TRUE(1, "slarfp_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarfp_basic();
    print_test_summary("slarfp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
