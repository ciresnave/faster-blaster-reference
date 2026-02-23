/* Test for dlaesy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaesy_(double *a, double *b, double *c, double *rt1, double *rt2, double *evscal, double *cs1, double *sn1);

static void test_dlaesy_basic(void) {
    TEST_SUITE("dlaesy_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_a[4] = {0.0};
    static double _buf_b[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_rt1[4] = {0.0};
    static double _buf_rt2[4] = {0.0};
    static double _buf_evscal[4] = {0.0};
    static double _buf_cs1[4] = {0.0};
    static double _buf_sn1[4] = {0.0};
        dlaesy_(
        _buf_a,
        _buf_b,
        _buf_c,
        _buf_rt1,
        _buf_rt2,
        _buf_evscal,
        _buf_cs1,
        _buf_sn1
    );
        ASSERT_TRUE(1, "dlaesy_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaesy_basic();
    print_test_summary("dlaesy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
