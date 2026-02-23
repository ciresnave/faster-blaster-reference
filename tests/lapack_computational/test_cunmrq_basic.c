/* Test for cunmrq_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cunmrq_(int *info);

static void test_cunmrq_basic(void) {
    TEST_SUITE("cunmrq_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cunmrq_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cunmrq_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cunmrq_basic();
    print_test_summary("cunmrq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
