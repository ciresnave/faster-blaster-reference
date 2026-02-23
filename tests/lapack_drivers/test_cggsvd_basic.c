/* Test for cggsvd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cggsvd_(int *n, int *info);

static void test_cggsvd_basic(void) {
    TEST_SUITE("cggsvd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        cggsvd_(&n, &info);
    ASSERT_TRUE(info == 0, "cggsvd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cggsvd_basic();
    print_test_summary("cggsvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
