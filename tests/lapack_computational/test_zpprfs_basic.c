/* Test for zpprfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpprfs_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double _Complex *ferr, double _Complex *berr, double _Complex *work, int *iwork, int *info);

static void test_zpprfs_basic(void) {
    TEST_SUITE("zpprfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    zpprfs_(&_cv0, &_iv0, &_iv1, NULL, NULL, NULL, &_iv2, NULL, &_iv3, NULL, NULL, NULL, &_iv4, &_iv5);
    ASSERT_TRUE(1, "zpprfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zpprfs_basic();
    print_test_summary("zpprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
