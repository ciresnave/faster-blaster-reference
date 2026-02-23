/* Test for slarnv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slarnv_(int *idist, unsigned int *iseed, int *n, float *x);

static void test_slarnv_basic(void) {
    TEST_SUITE("slarnv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int idist = 0;
    int iseed = 0;
    int n = 0;
    float x[1] = {0.0f};
        slarnv_(&idist, &iseed, &n, x);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slarnv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slarnv_basic();
    print_test_summary("slarnv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
