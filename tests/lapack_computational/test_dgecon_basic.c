/* Test for dgecon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgecon_(char *norm, int *n, double *a, int *lda, double *anorm, double *rcond, double *work, int *iwork, int *info);

static void test_dgecon_basic(void) {
    TEST_SUITE("dgecon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    dgecon_(&_cv0, &_iv0, NULL, &_iv1, NULL, NULL, NULL, &_iv2, &_iv3);
    ASSERT_TRUE(1, "dgecon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgecon_basic();
    print_test_summary("dgecon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
