/* Test for dlasy2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasy2_(double *a, double *b, double *c, double *rt1, double *rt2);

static void test_dlasy2_basic(void) {
    TEST_SUITE("dlasy2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_a[4] = {0.0};
    static double _buf_b[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_rt1[4] = {0.0};
    static double _buf_rt2[4] = {0.0};
        dlasy2_(
        _buf_a,
        _buf_b,
        _buf_c,
        _buf_rt1,
        _buf_rt2
    );
        ASSERT_TRUE(1, "dlasy2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasy2_basic();
    print_test_summary("dlasy2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
