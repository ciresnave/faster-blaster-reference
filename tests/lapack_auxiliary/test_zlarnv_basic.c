/* Test for zlarnv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlarnv_(int *idist, int *iseed, int *n, double *x);

static void test_zlarnv_basic(void) {
    TEST_SUITE("zlarnv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int idist = 0;
    int iseed = 0;
    int n = 0;
    double x[1] = {0.0};
        zlarnv_(&idist, &iseed, &n, x);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlarnv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlarnv_basic();
    print_test_summary("zlarnv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
