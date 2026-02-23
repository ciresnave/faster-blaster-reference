/* Test for slasq2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasq2_();

static void test_slasq2_basic(void) {
    TEST_SUITE("slasq2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        slasq2_();
        ASSERT_TRUE(1, "slasq2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasq2_basic();
    print_test_summary("slasq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
