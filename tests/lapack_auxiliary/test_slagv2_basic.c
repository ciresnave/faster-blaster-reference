/* Test for slagv2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slagv2_(int *n, float *x, float *y, float *z, int *info);

static void test_slagv2_basic(void) {
    TEST_SUITE("slagv2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float x[1] = {0.0f};
    float y[1] = {0.0f};
    float z[1] = {0.0f};
    int info = 0;
        slagv2_(&n, x, y, z, &info);
    ASSERT_TRUE(info == 0, "slagv2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slagv2_basic();
    print_test_summary("slagv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
