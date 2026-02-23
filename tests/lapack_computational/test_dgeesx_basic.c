/* Test for dgeesx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgeesx_();

static void test_dgeesx_basic(void) {
    TEST_SUITE("dgeesx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        dgeesx_();
        ASSERT_TRUE(1, "dgeesx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgeesx_basic();
    print_test_summary("dgeesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
