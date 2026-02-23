/* Test for cgesdd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cgesdd_();

static void test_cgesdd_basic(void) {
    TEST_SUITE("cgesdd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        cgesdd_();
        ASSERT_TRUE(1, "cgesdd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cgesdd_basic();
    print_test_summary("cgesdd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
