/* Test for ssterf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ssterf_(const int *n, float *d, float *e, int *info);

static void test_ssterf_basic(void) {
    TEST_SUITE("ssterf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float d[1] = {0.0f};
    float e[1] = {0.0f};
    int info = 0;
        ssterf_(&n, d, e, &info);
    ASSERT_TRUE(info == 0, "ssterf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ssterf_basic();
    print_test_summary("ssterf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
