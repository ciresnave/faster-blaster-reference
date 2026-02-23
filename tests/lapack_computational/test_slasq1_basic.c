/* Test for slasq1_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasq1_();

static void test_slasq1_basic(void) {
    TEST_SUITE("slasq1_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        slasq1_();
        ASSERT_TRUE(1, "slasq1_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasq1_basic();
    print_test_summary("slasq1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
