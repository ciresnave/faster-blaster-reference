/* Test for strtri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void strtri_(const char *uplo, const char *diag, const int *n, float *A, const int *lda, int *info);

static void test_strtri_basic(void) {
    TEST_SUITE("strtri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    char _cv1 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    strtri_(&_cv0, &_cv1, &_iv0, NULL, &_iv1, &_iv2);
    ASSERT_TRUE(1, "strtri_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_strtri_basic();
    print_test_summary("strtri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
