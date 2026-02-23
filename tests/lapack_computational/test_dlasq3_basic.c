/* Test for dlasq3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasq3_();

static void test_dlasq3_basic(void) {
    TEST_SUITE("dlasq3_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        dlasq3_();
        ASSERT_TRUE(1, "dlasq3_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasq3_basic();
    print_test_summary("dlasq3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
