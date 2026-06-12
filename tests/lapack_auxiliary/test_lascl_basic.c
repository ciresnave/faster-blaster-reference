/* Legacy placeholder smoke test kept only to preserve the test target. */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

static void test_legacy_lascl_placeholder(void) {
    TEST_SUITE("legacy lascl placeholder");
    TEST_CASE("Placeholder smoke test stays inert");
    {
        ASSERT_TRUE(1, "legacy lascl placeholder");
    }
}

int main(void) {
    srand(42);
    test_legacy_lascl_placeholder();
    print_test_summary("legacy lascl placeholder");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
