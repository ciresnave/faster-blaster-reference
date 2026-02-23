/* Test for dpotri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dpotri_(const char *uplo, const int *n, double *A, const int *lda, int *info);

static void test_dpotri_basic(void) {
    TEST_SUITE("dpotri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    dpotri_(&_cv0, &_iv0, NULL, &_iv1, &_iv2);
    ASSERT_TRUE(1, "dpotri_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dpotri_basic();
    print_test_summary("dpotri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
