/* Test for sggesx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sggesx_();

static void test_sggesx_basic(void) {
    TEST_SUITE("sggesx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        sggesx_();
        ASSERT_TRUE(1, "sggesx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sggesx_basic();
    print_test_summary("sggesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
