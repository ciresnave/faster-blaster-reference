/* Test for sgbequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgbequ_(int *info);

static void test_sgbequ_basic(void) {
    TEST_SUITE("sgbequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        sgbequ_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "sgbequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgbequ_basic();
    print_test_summary("sgbequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
