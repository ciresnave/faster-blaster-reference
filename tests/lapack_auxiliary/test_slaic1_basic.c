/* Test for slaic1_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slaic1_(int *n, float *x, float *y, float *z, int *info);

static void test_slaic1_basic(void) {
    TEST_SUITE("slaic1_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float x[1] = {0.0f};
    float y[1] = {0.0f};
    float z[1] = {0.0f};
    int info = 0;
        slaic1_(&n, x, y, z, &info);
    ASSERT_TRUE(info == 0, "slaic1_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slaic1_basic();
    print_test_summary("slaic1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
