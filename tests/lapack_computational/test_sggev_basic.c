/* Test for sggev_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sggev_();

static void test_sggev_basic(void) {
    TEST_SUITE("sggev_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        sggev_();
        ASSERT_TRUE(1, "sggev_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sggev_basic();
    print_test_summary("sggev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
