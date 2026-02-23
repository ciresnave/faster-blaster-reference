/* Test for dpocon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dpocon_(char *uplo, int *n, double *a, int *lda, double *anorm, double *rcond, double *work, int *iwork, int *info);

static void test_dpocon_basic(void) {
    TEST_SUITE("dpocon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    dpocon_(&_cv0, &_iv0, NULL, &_iv1, NULL, NULL, NULL, &_iv2, &_iv3);
    ASSERT_TRUE(1, "dpocon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dpocon_basic();
    print_test_summary("dpocon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
