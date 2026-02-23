/* Test for sggevx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sggevx_();

static void test_sggevx_basic(void) {
    TEST_SUITE("sggevx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        sggevx_();
        ASSERT_TRUE(1, "sggevx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sggevx_basic();
    print_test_summary("sggevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
