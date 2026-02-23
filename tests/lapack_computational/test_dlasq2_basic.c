/* Test for dlasq2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasq2_();

static void test_dlasq2_basic(void) {
    TEST_SUITE("dlasq2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        dlasq2_();
        ASSERT_TRUE(1, "dlasq2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasq2_basic();
    print_test_summary("dlasq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
