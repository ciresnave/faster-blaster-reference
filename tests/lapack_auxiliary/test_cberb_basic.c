/* Test for cberb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cberb_(int *n, int *nrhs, float *x, int *ldx, float *berr);

static void test_cberb_basic(void) {
    TEST_SUITE("cberb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_nrhs = 0;
    static float _buf_x[4] = {0.0f};
    int _p_ldx = 0;
    static float _buf_berr[4] = {0.0f};
        cberb_(
        &_p_n,
        &_p_nrhs,
        _buf_x,
        &_p_ldx,
        _buf_berr
    );
        ASSERT_TRUE(1, "cberb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cberb_basic();
    print_test_summary("cberb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
