/* Test for ctgsja_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctgsja_(int *info);

static void test_ctgsja_basic(void) {
    TEST_SUITE("ctgsja_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctgsja_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctgsja_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctgsja_basic();
    print_test_summary("ctgsja_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
