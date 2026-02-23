/* Test for cgesvd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgesvd_(int *n, int *info);

static void test_cgesvd_basic(void) {
    TEST_SUITE("cgesvd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        cgesvd_(&n, &info);
    ASSERT_TRUE(info == 0, "cgesvd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgesvd_basic();
    print_test_summary("cgesvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
