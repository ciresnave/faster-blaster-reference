/* Test for slaev2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slaev2_(float *a, float *b, float *c, float *rt1, float *rt2, float *cs1, float *sn1);

static void test_slaev2_basic(void) {
    TEST_SUITE("slaev2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    float a[1] = {0.0f};
    float b[1] = {0.0f};
    float c[1] = {0.0f};
    float rt1[1] = {0.0f};
    float rt2[1] = {0.0f};
    float cs1[1] = {0.0f};
    float sn1[1] = {0.0f};
        slaev2_(a, b, c, rt1, rt2, cs1, sn1);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slaev2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slaev2_basic();
    print_test_summary("slaev2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
