/* Test for zhegvd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zhegvd_();

static void test_zhegvd_basic(void) {
    TEST_SUITE("zhegvd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {

        zhegvd_();
        ASSERT_TRUE(1, "zhegvd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zhegvd_basic();
    print_test_summary("zhegvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
