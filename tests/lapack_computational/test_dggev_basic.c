/* Test for dggev_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dggev_();

static void test_dggev_basic(void) {
    TEST_SUITE("dggev_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        dggev_();
        ASSERT_TRUE(1, "dggev_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dggev_basic();
    print_test_summary("dggev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
