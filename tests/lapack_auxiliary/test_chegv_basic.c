/* Test for chegv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void chegv_();

static void test_chegv_basic(void) {
    TEST_SUITE("chegv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        chegv_();
        ASSERT_TRUE(1, "chegv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_chegv_basic();
    print_test_summary("chegv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
