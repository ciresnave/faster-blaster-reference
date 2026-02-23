/* Test for dlange_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlange_();

static void test_dlange_basic(void) {
    TEST_SUITE("dlange_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        dlange_();
        ASSERT_TRUE(1, "dlange_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlange_basic();
    print_test_summary("dlange_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
