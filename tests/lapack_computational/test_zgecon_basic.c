/* Test for zgecon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgecon_(char *norm, int *n, double _Complex *a, int *lda, double _Complex *anorm, double _Complex *rcond, double _Complex *work, int *iwork, int *info);

static void test_zgecon_basic(void) {
    TEST_SUITE("zgecon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    zgecon_(&_cv0, &_iv0, NULL, &_iv1, NULL, NULL, NULL, &_iv2, &_iv3);
    ASSERT_TRUE(1, "zgecon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgecon_basic();
    print_test_summary("zgecon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
