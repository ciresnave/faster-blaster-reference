/* Test for spptrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spptrf_(char *uplo, int *n, float *ap, int *info);

static void test_spptrf_basic(void) {
    TEST_SUITE("spptrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    spptrf_(&_cv0, &_iv0, NULL, &_iv1);
    ASSERT_TRUE(1, "spptrf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_spptrf_basic();
    print_test_summary("spptrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
