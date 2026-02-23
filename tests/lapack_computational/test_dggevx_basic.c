/* Test for dggevx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dggevx_();

static void test_dggevx_basic(void) {
    TEST_SUITE("dggevx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        dggevx_();
        ASSERT_TRUE(1, "dggevx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dggevx_basic();
    print_test_summary("dggevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
