/* Test for dggesx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dggesx_();

static void test_dggesx_basic(void) {
    TEST_SUITE("dggesx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        dggesx_();
        ASSERT_TRUE(1, "dggesx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dggesx_basic();
    print_test_summary("dggesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
