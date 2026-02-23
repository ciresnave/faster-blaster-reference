/* Test for dlasrt_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlasrt_(const char *id, const int *n, double *d, int *info);

static void test_dlasrt_basic(void) {
    TEST_SUITE("dlasrt_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char id = 'N';
    int n = 0;
    double d[1] = {0.0};
    int info = 0;
        dlasrt_(&id, &n, d, &info);
    ASSERT_TRUE(info == 0, "dlasrt_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlasrt_basic();
    print_test_summary("dlasrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
