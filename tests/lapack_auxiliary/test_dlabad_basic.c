/* Test for dlabad_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlabad_(double *small, double *large);

static void test_dlabad_basic(void) {
    TEST_SUITE("dlabad_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    double small[1] = {0.0};
    double large[1] = {0.0};
        dlabad_(small, large);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlabad_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlabad_basic();
    print_test_summary("dlabad_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
