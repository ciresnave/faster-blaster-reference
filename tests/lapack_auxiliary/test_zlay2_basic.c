/* Test for zlay2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zlay2_(double _Complex *a, double _Complex *b, double _Complex *c, double _Complex *rt1, double _Complex *rt2);

static void test_zlay2_basic(void) {
    TEST_SUITE("zlay2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _Complex _buf_a[4] = {0};
    static double _Complex _buf_b[4] = {0};
    static double _Complex _buf_c[4] = {0};
    static double _Complex _buf_rt1[4] = {0};
    static double _Complex _buf_rt2[4] = {0};
        zlay2_(
        _buf_a,
        _buf_b,
        _buf_c,
        _buf_rt1,
        _buf_rt2
    );
        ASSERT_TRUE(1, "zlay2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zlay2_basic();
    print_test_summary("zlay2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
