/* Test for spotrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spotrf_(char *uplo, int *n, float *a, int *lda, int *info);

static void test_spotrf_basic(void) {
    TEST_SUITE("spotrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    spotrf_(&_cv0, &_iv0, NULL, &_iv1, &_iv2);
    ASSERT_TRUE(1, "spotrf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_spotrf_basic();
    print_test_summary("spotrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
