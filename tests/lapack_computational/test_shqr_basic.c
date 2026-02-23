/* Test for shqr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void shqr_(int *m, int *n, float *h, int *ldh, float *tau, int *info);

static void test_shqr_basic(void) {
    TEST_SUITE("shqr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_h[4] = {0.0f};
    int _p_ldh = 0;
    static float _buf_tau[4] = {0.0f};
    int _p_info = 0;
        shqr_(
        &_p_m,
        &_p_n,
        _buf_h,
        &_p_ldh,
        _buf_tau,
        &_p_info
    );
        ASSERT_TRUE(1, "shqr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_shqr_basic();
    print_test_summary("shqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
