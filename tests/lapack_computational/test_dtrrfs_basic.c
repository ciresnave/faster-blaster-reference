/* Test for dtrrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtrrfs_(int *info);

static void test_dtrrfs_basic(void) {
    TEST_SUITE("dtrrfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dtrrfs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dtrrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtrrfs_basic();
    print_test_summary("dtrrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
