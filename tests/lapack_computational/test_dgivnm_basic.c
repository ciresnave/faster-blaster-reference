/* Test for dgivnm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgivnm_(double *a, double *b, double *c, double *s, double *r);

static void test_dgivnm_basic(void) {
    TEST_SUITE("dgivnm_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_a[4] = {0.0};
    static double _buf_b[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_s[4] = {0.0};
    static double _buf_r[4] = {0.0};
        dgivnm_(
        _buf_a,
        _buf_b,
        _buf_c,
        _buf_s,
        _buf_r
    );
        ASSERT_TRUE(1, "dgivnm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgivnm_basic();
    print_test_summary("dgivnm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
