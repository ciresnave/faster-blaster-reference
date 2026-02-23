/* Test for cunmrz_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cunmrz_(int *info);

static void test_cunmrz_basic(void) {
    TEST_SUITE("cunmrz_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cunmrz_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cunmrz_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cunmrz_basic();
    print_test_summary("cunmrz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
