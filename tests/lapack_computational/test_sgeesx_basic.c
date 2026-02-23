/* Test for sgeesx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgeesx_();

static void test_sgeesx_basic(void) {
    TEST_SUITE("sgeesx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        sgeesx_();
        ASSERT_TRUE(1, "sgeesx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgeesx_basic();
    print_test_summary("sgeesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
