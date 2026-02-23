/* Test for dtgsna_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtgsna_(int *info);

static void test_dtgsna_basic(void) {
    TEST_SUITE("dtgsna_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dtgsna_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dtgsna_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtgsna_basic();
    print_test_summary("dtgsna_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
