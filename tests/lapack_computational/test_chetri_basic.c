/* Test for chetri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void chetri_(int *info);

static void test_chetri_basic(void) {
    TEST_SUITE("chetri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        chetri_(&info);
    ASSERT_TRUE(info == 0, "chetri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_chetri_basic();
    print_test_summary("chetri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
