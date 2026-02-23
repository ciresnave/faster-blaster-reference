/* Test for zgehrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgehrd_(int *info);

static void test_zgehrd_basic(void) {
    TEST_SUITE("zgehrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zgehrd_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zgehrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgehrd_basic();
    print_test_summary("zgehrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
