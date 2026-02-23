/* Test for slay2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slay2_(float *a, float *b, float *c, float *rt1, float *rt2);

static void test_slay2_basic(void) {
    TEST_SUITE("slay2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_a[4] = {0.0f};
    static float _buf_b[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_rt1[4] = {0.0f};
    static float _buf_rt2[4] = {0.0f};
        slay2_(
        _buf_a,
        _buf_b,
        _buf_c,
        _buf_rt1,
        _buf_rt2
    );
        ASSERT_TRUE(1, "slay2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slay2_basic();
    print_test_summary("slay2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
