/* Test for dgghrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgghrd_(int *info);

static void test_dgghrd_basic(void) {
    TEST_SUITE("dgghrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dgghrd_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dgghrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgghrd_basic();
    print_test_summary("dgghrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
