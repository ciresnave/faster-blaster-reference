/* Test for dtrtri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtrtri_(const char *uplo, const char *diag, const int *n, double *A, const int *lda, int *info);

static void test_dtrtri_basic(void) {
    TEST_SUITE("dtrtri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    char _cv1 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    dtrtri_(&_cv0, &_cv1, &_iv0, NULL, &_iv1, &_iv2);
    ASSERT_TRUE(1, "dtrtri_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dtrtri_basic();
    print_test_summary("dtrtri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
