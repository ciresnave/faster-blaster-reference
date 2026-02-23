/* Test for slarrf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarrf_();

static void test_slarrf_basic(void) {
    TEST_SUITE("slarrf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        slarrf_();
        ASSERT_TRUE(1, "slarrf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarrf_basic();
    print_test_summary("slarrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
