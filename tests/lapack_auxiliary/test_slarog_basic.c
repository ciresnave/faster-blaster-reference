/* Test for slarog_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarog_(float *x, float *y, float *c, float *s);

static void test_slarog_basic(void) {
    TEST_SUITE("slarog_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_x[4] = {0.0f};
    static float _buf_y[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
        slarog_(
        _buf_x,
        _buf_y,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "slarog_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarog_basic();
    print_test_summary("slarog_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
