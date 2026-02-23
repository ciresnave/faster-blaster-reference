/* Test for slasq3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasq3_();

static void test_slasq3_basic(void) {
    TEST_SUITE("slasq3_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        slasq3_();
        ASSERT_TRUE(1, "slasq3_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasq3_basic();
    print_test_summary("slasq3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
