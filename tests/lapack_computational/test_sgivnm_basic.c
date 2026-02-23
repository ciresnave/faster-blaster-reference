/* Test for sgivnm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgivnm_(float *a, float *b, float *c, float *s, float *r);

static void test_sgivnm_basic(void) {
    TEST_SUITE("sgivnm_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_a[4] = {0.0f};
    static float _buf_b[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
    static float _buf_r[4] = {0.0f};
        sgivnm_(
        _buf_a,
        _buf_b,
        _buf_c,
        _buf_s,
        _buf_r
    );
        ASSERT_TRUE(1, "sgivnm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgivnm_basic();
    print_test_summary("sgivnm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
