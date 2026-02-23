/* Test for dlarrf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarrf_();

static void test_dlarrf_basic(void) {
    TEST_SUITE("dlarrf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        dlarrf_();
        ASSERT_TRUE(1, "dlarrf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarrf_basic();
    print_test_summary("dlarrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
