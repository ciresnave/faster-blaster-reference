/* Test for sstev2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sstev2_(const float *a, const float *b, const float *c, float *w1, float *w2, float *cs1, float *sn1, int *info);

static void test_sstev2_basic(void) {
    TEST_SUITE("sstev2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_a[4] = {0.0f};
    static float _buf_b[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_w1[4] = {0.0f};
    static float _buf_w2[4] = {0.0f};
    static float _buf_cs1[4] = {0.0f};
    static float _buf_sn1[4] = {0.0f};
    int _p_info = 0;
        sstev2_(
        _buf_a,
        _buf_b,
        _buf_c,
        _buf_w1,
        _buf_w2,
        _buf_cs1,
        _buf_sn1,
        &_p_info
    );
        ASSERT_TRUE(1, "sstev2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sstev2_basic();
    print_test_summary("sstev2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
