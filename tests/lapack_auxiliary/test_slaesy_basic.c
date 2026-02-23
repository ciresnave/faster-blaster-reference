/* Test for slaesy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaesy_(float *a, float *b, float *c, float *rt1, float *rt2, float *evscal, float *cs1, float *sn1);

static void test_slaesy_basic(void) {
    TEST_SUITE("slaesy_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_a[4] = {0.0f};
    static float _buf_b[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_rt1[4] = {0.0f};
    static float _buf_rt2[4] = {0.0f};
    static float _buf_evscal[4] = {0.0f};
    static float _buf_cs1[4] = {0.0f};
    static float _buf_sn1[4] = {0.0f};
        slaesy_(
        _buf_a,
        _buf_b,
        _buf_c,
        _buf_rt1,
        _buf_rt2,
        _buf_evscal,
        _buf_cs1,
        _buf_sn1
    );
        ASSERT_TRUE(1, "slaesy_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaesy_basic();
    print_test_summary("slaesy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
