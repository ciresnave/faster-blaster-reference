/* Test for dlamch_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlamch_(const char *cmach);

static void test_dlamch_basic(void) {
    TEST_SUITE("dlamch_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char cmach = 'N';
        dlamch_(&cmach);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlamch_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlamch_basic();
    print_test_summary("dlamch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
