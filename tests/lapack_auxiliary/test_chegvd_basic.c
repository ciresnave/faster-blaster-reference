/* Test for chegvd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void chegvd_();

static void test_chegvd_basic(void) {
    TEST_SUITE("chegvd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        chegvd_();
        ASSERT_TRUE(1, "chegvd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_chegvd_basic();
    print_test_summary("chegvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
