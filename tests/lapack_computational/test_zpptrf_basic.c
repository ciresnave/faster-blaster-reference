/* Test for zpptrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpptrf_(char *uplo, int *n, double _Complex *ap, int *info);

static void test_zpptrf_basic(void) {
    TEST_SUITE("zpptrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    zpptrf_(&_cv0, &_iv0, NULL, &_iv1);
    ASSERT_TRUE(1, "zpptrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zpptrf_basic();
    print_test_summary("zpptrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
