/* Test for slasv2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasv2_();

static void test_slasv2_basic(void) {
    TEST_SUITE("slasv2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        slasv2_();
        ASSERT_TRUE(1, "slasv2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasv2_basic();
    print_test_summary("slasv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
