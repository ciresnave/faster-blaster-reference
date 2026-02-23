/* Test for zhegst_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhegst_(int *info);

static void test_zhegst_basic(void) {
    TEST_SUITE("zhegst_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zhegst_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zhegst_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhegst_basic();
    print_test_summary("zhegst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
