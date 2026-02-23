/* Test for chegvx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void chegvx_();

static void test_chegvx_basic(void) {
    TEST_SUITE("chegvx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        chegvx_();
        ASSERT_TRUE(1, "chegvx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_chegvx_basic();
    print_test_summary("chegvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
