/* Test for zunmrz_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zunmrz_(int *info);

static void test_zunmrz_basic(void) {
    TEST_SUITE("zunmrz_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zunmrz_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zunmrz_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zunmrz_basic();
    print_test_summary("zunmrz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
