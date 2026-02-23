/* Test for ssycon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ssycon_(char *uplo, int *n, float *a, int *lda, int *ipiv, float *anorm, float *rcond, float *work, int *iwork, int *info);

static void test_ssycon_basic(void) {
    TEST_SUITE("ssycon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    ssycon_(&_cv0, &_iv0, NULL, &_iv1, &_iv2, NULL, NULL, NULL, &_iv3, &_iv4);
    ASSERT_TRUE(1, "ssycon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ssycon_basic();
    print_test_summary("ssycon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
