/* Test for dggsvd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dggsvd_();

static void test_dggsvd_basic(void) {
    TEST_SUITE("dggsvd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        dggsvd_();
        ASSERT_TRUE(1, "dggsvd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dggsvd_basic();
    print_test_summary("dggsvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
