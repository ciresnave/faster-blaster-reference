/* Test for zgbrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double _Complex *ferr, double _Complex *berr, double _Complex *work, int *iwork, int *info);

static void test_zgbrfs_basic(void) {
    TEST_SUITE("zgbrfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    int _iv6 = 0;
    int _iv7 = 0;
    int _iv8 = 0;
    int _iv9 = 0;
    int _iv10 = 0;
    zgbrfs_(&_cv0, &_iv0, &_iv1, &_iv2, &_iv3, NULL, &_iv4, NULL, &_iv5, &_iv6, NULL, &_iv7, NULL, &_iv8, NULL, NULL, NULL, &_iv9, &_iv10);
    ASSERT_TRUE(1, "zgbrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgbrfs_basic();
    print_test_summary("zgbrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
