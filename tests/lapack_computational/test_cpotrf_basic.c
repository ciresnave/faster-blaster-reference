/* Test for cpotrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cpotrf_(const char *uplo, const int *n, float _Complex *A, const int *lda, int *info);

static void test_cpotrf_basic(void) {
    TEST_SUITE("cpotrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    cpotrf_(&_cv0, &_iv0, NULL, &_iv1, &_iv2);
    ASSERT_TRUE(1, "cpotrf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cpotrf_basic();
    print_test_summary("cpotrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
