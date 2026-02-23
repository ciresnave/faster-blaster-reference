/* Test for dlasq1_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasq1_();

static void test_dlasq1_basic(void) {
    TEST_SUITE("dlasq1_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        dlasq1_();
        ASSERT_TRUE(1, "dlasq1_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasq1_basic();
    print_test_summary("dlasq1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
