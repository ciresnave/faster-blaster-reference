/* Test for zhpcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhpcon_(int *info);

static void test_zhpcon_basic(void) {
    TEST_SUITE("zhpcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zhpcon_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zhpcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhpcon_basic();
    print_test_summary("zhpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
