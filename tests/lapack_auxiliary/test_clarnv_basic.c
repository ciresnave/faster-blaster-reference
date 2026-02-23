/* Test for clarnv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clarnv_(int *idist, unsigned int *iseed, int *n, float _Complex *x);

static void test_clarnv_basic(void) {
    TEST_SUITE("clarnv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int idist = 0;
    int iseed = 0;
    int n = 0;
        clarnv_(&idist, &iseed, &n, NULL);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "clarnv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clarnv_basic();
    print_test_summary("clarnv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
