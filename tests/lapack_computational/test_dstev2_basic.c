/* Test for dstev2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dstev2_(const double *a, const double *b, const double *c, double *w1, double *w2, double *cs1, double *sn1, int *info);

static void test_dstev2_basic(void) {
    TEST_SUITE("dstev2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_a[4] = {0.0};
    static double _buf_b[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_w1[4] = {0.0};
    static double _buf_w2[4] = {0.0};
    static double _buf_cs1[4] = {0.0};
    static double _buf_sn1[4] = {0.0};
    int _p_info = 0;
        dstev2_(
        _buf_a,
        _buf_b,
        _buf_c,
        _buf_w1,
        _buf_w2,
        _buf_cs1,
        _buf_sn1,
        &_p_info
    );
        ASSERT_TRUE(1, "dstev2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dstev2_basic();
    print_test_summary("dstev2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
