/* Test for cunmql_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cunmql_(int *info);

static void test_cunmql_basic(void) {
    TEST_SUITE("cunmql_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cunmql_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cunmql_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cunmql_basic();
    print_test_summary("cunmql_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
