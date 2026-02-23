/* Test for spertb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void spertb_(int *n, float *d, float *e, float *sep, float *bound);

static void test_spertb_basic(void) {
    TEST_SUITE("spertb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_sep[4] = {0.0f};
    static float _buf_bound[4] = {0.0f};
        spertb_(
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_sep,
        _buf_bound
    );
        ASSERT_TRUE(1, "spertb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_spertb_basic();
    print_test_summary("spertb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
