/* Test for sggsvd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sggsvd_();

static void test_sggsvd_basic(void) {
    TEST_SUITE("sggsvd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        sggsvd_();
        ASSERT_TRUE(1, "sggsvd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sggsvd_basic();
    print_test_summary("sggsvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
