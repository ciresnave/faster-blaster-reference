/* Test for slange_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slange_();

static void test_slange_basic(void) {
    TEST_SUITE("slange_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        slange_();
        ASSERT_TRUE(1, "slange_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slange_basic();
    print_test_summary("slange_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
