/* Test for slasrt_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slasrt_(const char *id, const int *n, float *d, int *info);

static void test_slasrt_basic(void) {
    TEST_SUITE("slasrt_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char id = 'N';
    int n = 0;
    float d[1] = {0.0f};
    int info = 0;
        slasrt_(&id, &n, d, &info);
    ASSERT_TRUE(info == 0, "slasrt_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slasrt_basic();
    print_test_summary("slasrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
