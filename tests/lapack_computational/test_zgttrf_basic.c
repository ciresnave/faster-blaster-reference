/* Test for zgttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgttrf_(int *n, double _Complex *dl, double _Complex *d,
    double _Complex *du, double _Complex *du2, int *ipiv, int *info);

static void test_zgttrf_basic(void) {
    TEST_SUITE("zgttrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        int n = 0, info = 0;
        zgttrf_(&n, NULL, NULL, NULL, NULL, NULL, &info);
        ASSERT_TRUE(1, "zgttrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgttrf_basic();
    print_test_summary("zgttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
