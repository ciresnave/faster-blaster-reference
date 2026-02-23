/* Test for zlacgv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlacgv_(int *n, double _Complex *x, int *incx);

static void test_zlacgv_basic(void) {
    TEST_SUITE("zlacgv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double _Complex x[1] = {0.0};
    int incx = 0;
        zlacgv_(&n, x, &incx);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlacgv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlacgv_basic();
    print_test_summary("zlacgv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
