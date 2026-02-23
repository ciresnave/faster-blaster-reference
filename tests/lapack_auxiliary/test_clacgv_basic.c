/* Test for clacgv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clacgv_(int *n, float _Complex *x, int *incx);

static void test_clacgv_basic(void) {
    TEST_SUITE("clacgv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float _Complex x[1] = {0.0f};
    int incx = 0;
        clacgv_(&n, x, &incx);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "clacgv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clacgv_basic();
    print_test_summary("clacgv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
