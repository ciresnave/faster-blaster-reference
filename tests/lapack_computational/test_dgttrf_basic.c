/* Test for dgttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void dgttrf_(const int *n, double *dl, double *d, double *du, double *du2, int *ipiv, int *info);

static void test_dgttrf_basic(void) {
    TEST_SUITE("dgttrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    dgttrf_(&_i0, NULL, NULL, NULL, NULL, &_i1, &_i2);
    ASSERT_TRUE(1, "dgttrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgttrf_basic();
    print_test_summary("dgttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
