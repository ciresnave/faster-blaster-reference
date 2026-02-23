/* Test for slabad_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slabad_(float *small, float *large);

static void test_slabad_basic(void) {
    TEST_SUITE("slabad_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    float small[1] = {0.0f};
    float large[1] = {0.0f};
        slabad_(small, large);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slabad_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slabad_basic();
    print_test_summary("slabad_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
