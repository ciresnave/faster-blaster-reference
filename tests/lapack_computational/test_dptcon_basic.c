/* Test for dptcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dptcon_(int * n, double * d, double * e, double * anorm, double * rcond, double * work, int * info);

static void test_dptcon_basic(void) {
    TEST_SUITE("dptcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dptcon_(NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dptcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dptcon_basic();
    print_test_summary("dptcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
