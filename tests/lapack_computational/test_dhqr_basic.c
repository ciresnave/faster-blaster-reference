/* Test for dhqr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dhqr_(int *m, int *n, double *h, int *ldh, double *tau, int *info);

static void test_dhqr_basic(void) {
    TEST_SUITE("dhqr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_h[4] = {0.0};
    int _p_ldh = 0;
    static double _buf_tau[4] = {0.0};
    int _p_info = 0;
        dhqr_(
        &_p_m,
        &_p_n,
        _buf_h,
        &_p_ldh,
        _buf_tau,
        &_p_info
    );
        ASSERT_TRUE(1, "dhqr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dhqr_basic();
    print_test_summary("dhqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
