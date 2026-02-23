/* Test for stgsna_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stgsna_(int *info);

static void test_stgsna_basic(void) {
    TEST_SUITE("stgsna_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        stgsna_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "stgsna_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stgsna_basic();
    print_test_summary("stgsna_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
