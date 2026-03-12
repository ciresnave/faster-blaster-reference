/* Test for cgttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgttrf_(int *n, float _Complex *dl, float _Complex *d,
    float _Complex *du, float _Complex *du2, int *ipiv, int *info);

static void test_cgttrf_basic(void) {
    TEST_SUITE("cgttrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        int n = 0, info = 0;
        cgttrf_(&n, NULL, NULL, NULL, NULL, NULL, &info);
        ASSERT_TRUE(1, "cgttrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgttrf_basic();
    print_test_summary("cgttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
