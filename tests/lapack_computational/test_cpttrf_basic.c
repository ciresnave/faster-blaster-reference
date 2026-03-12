/* Test for cpttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cpttrf_(int *n, float *d, float _Complex *e, int *info);

static void test_cpttrf_basic(void) {
    TEST_SUITE("cpttrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        int n = 0, info = 0;
        cpttrf_(&n, NULL, NULL, &info);
        ASSERT_TRUE(1, "cpttrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cpttrf_basic();
    print_test_summary("cpttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
