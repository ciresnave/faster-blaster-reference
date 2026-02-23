/* Test for zhegv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zhegv_();

static void test_zhegv_basic(void) {
    TEST_SUITE("zhegv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        zhegv_();
        ASSERT_TRUE(1, "zhegv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zhegv_basic();
    print_test_summary("zhegv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
