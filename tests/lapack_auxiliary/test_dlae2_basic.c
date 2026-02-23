/* Test for dlae2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlae2_(double *a, double *b, double *c, double *rt1, double *rt2);

static void test_dlae2_basic(void) {
    TEST_SUITE("dlae2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_a[4] = {0.0};
    static double _buf_b[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_rt1[4] = {0.0};
    static double _buf_rt2[4] = {0.0};
        dlae2_(
        _buf_a,
        _buf_b,
        _buf_c,
        _buf_rt1,
        _buf_rt2
    );
        ASSERT_TRUE(1, "dlae2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlae2_basic();
    print_test_summary("dlae2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
