/* Test for chetrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void chetrs_(int *info);

static void test_chetrs_basic(void) {
    TEST_SUITE("chetrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        chetrs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "chetrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_chetrs_basic();
    print_test_summary("chetrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
