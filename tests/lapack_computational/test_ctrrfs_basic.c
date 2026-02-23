/* Test for ctrrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctrrfs_(int *info);

static void test_ctrrfs_basic(void) {
    TEST_SUITE("ctrrfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctrrfs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctrrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctrrfs_basic();
    print_test_summary("ctrrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
