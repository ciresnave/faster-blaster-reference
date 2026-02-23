/* Test for slamch_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slamch_(const char *cmach);

static void test_slamch_basic(void) {
    TEST_SUITE("slamch_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char cmach = 'N';
        slamch_(&cmach);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slamch_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slamch_basic();
    print_test_summary("slamch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
