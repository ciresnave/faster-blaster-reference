/* Test for slartj_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slartj_(float *c, float *s, float *c_inv, float *s_inv);

static void test_slartj_basic(void) {
    TEST_SUITE("slartj_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
    static float _buf_c_inv[4] = {0.0f};
    static float _buf_s_inv[4] = {0.0f};
        slartj_(
        _buf_c,
        _buf_s,
        _buf_c_inv,
        _buf_s_inv
    );
        ASSERT_TRUE(1, "slartj_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slartj_basic();
    print_test_summary("slartj_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
