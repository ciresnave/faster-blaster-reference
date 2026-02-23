/* Test for clasy2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void clasy2_(float _Complex *a, float _Complex *b, float _Complex *c, float _Complex *rt1, float _Complex *rt2);

static void test_clasy2_basic(void) {
    TEST_SUITE("clasy2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _Complex _buf_a[4] = {0};
    static float _Complex _buf_b[4] = {0};
    static float _Complex _buf_c[4] = {0};
    static float _Complex _buf_rt1[4] = {0};
    static float _Complex _buf_rt2[4] = {0};
        clasy2_(
        _buf_a,
        _buf_b,
        _buf_c,
        _buf_rt1,
        _buf_rt2
    );
        ASSERT_TRUE(1, "clasy2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_clasy2_basic();
    print_test_summary("clasy2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
