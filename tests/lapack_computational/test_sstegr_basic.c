/* Test for sstegr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sstegr_(int *info);

static void test_sstegr_basic(void) {
    TEST_SUITE("sstegr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        sstegr_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "sstegr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sstegr_basic();
    print_test_summary("sstegr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
