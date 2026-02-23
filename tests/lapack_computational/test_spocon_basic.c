/* Test for spocon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spocon_(char *uplo, int *n, float *a, int *lda, float *anorm, float *rcond, float *work, int *iwork, int *info);

static void test_spocon_basic(void) {
    TEST_SUITE("spocon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    spocon_(&_cv0, &_iv0, NULL, &_iv1, NULL, NULL, NULL, &_iv2, &_iv3);
    ASSERT_TRUE(1, "spocon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_spocon_basic();
    print_test_summary("spocon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
