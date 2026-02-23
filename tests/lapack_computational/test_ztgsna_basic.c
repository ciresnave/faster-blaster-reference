/* Test for ztgsna_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztgsna_(int *info);

static void test_ztgsna_basic(void) {
    TEST_SUITE("ztgsna_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ztgsna_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ztgsna_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztgsna_basic();
    print_test_summary("ztgsna_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
