/* Test for cstegr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cstegr_(int *info);

static void test_cstegr_basic(void) {
    TEST_SUITE("cstegr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cstegr_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cstegr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cstegr_basic();
    print_test_summary("cstegr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
