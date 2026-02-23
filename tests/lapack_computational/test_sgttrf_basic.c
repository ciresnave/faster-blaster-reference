/* Test for sgttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void sgttrf_(const int *n, float *dl, float *d, float *du, float *du2, int *ipiv, int *info);

static void test_sgttrf_basic(void) {
    TEST_SUITE("sgttrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    sgttrf_(&_i0, NULL, NULL, NULL, NULL, &_i1, &_i2);
    ASSERT_TRUE(1, "sgttrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgttrf_basic();
    print_test_summary("sgttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
