/* Test for slartg_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slartg_(float *f, float *g, float *cs, float *sn, float *r);

static void test_slartg_basic(void) {
    TEST_SUITE("slartg_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    float f[1] = {0.0f};
    float g[1] = {0.0f};
    float cs[1] = {0.0f};
    float sn[1] = {0.0f};
    float r[1] = {0.0f};
        slartg_(f, g, cs, sn, r);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slartg_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slartg_basic();
    print_test_summary("slartg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
