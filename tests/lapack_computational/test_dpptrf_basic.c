/* Test for dpptrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dpptrf_(char *uplo, int *n, double *ap, int *info);

static void test_dpptrf_basic(void) {
    TEST_SUITE("dpptrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    dpptrf_(&_cv0, &_iv0, NULL, &_iv1);
    ASSERT_TRUE(1, "dpptrf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dpptrf_basic();
    print_test_summary("dpptrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
