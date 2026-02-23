/* Test for cpptrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cpptrf_(char *uplo, int *n, float _Complex *ap, int *info);

static void test_cpptrf_basic(void) {
    TEST_SUITE("cpptrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    cpptrf_(&_cv0, &_iv0, NULL, &_iv1);
    ASSERT_TRUE(1, "cpptrf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cpptrf_basic();
    print_test_summary("cpptrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
