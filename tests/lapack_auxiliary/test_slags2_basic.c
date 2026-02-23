/* Test for slags2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slags2_(int *n, float *x, float *y, float *z, int *info);

static void test_slags2_basic(void) {
    TEST_SUITE("slags2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float x[1] = {0.0f};
    float y[1] = {0.0f};
    float z[1] = {0.0f};
    int info = 0;
        slags2_(&n, x, y, z, &info);
    ASSERT_TRUE(info == 0, "slags2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slags2_basic();
    print_test_summary("slags2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
