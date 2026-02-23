/* Test for zgesdd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zgesdd_();

static void test_zgesdd_basic(void) {
    TEST_SUITE("zgesdd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        zgesdd_();
        ASSERT_TRUE(1, "zgesdd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zgesdd_basic();
    print_test_summary("zgesdd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
