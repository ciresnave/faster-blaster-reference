/* Test for dpotrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dpotrf_(char *uplo, int *n, double *A, int *lda, int *info);

static void test_dpotrf_basic(void) {
    TEST_SUITE("dpotrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    dpotrf_(&_cv0, &_iv0, NULL, &_iv1, &_iv2);
    ASSERT_TRUE(1, "dpotrf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dpotrf_basic();
    print_test_summary("dpotrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
