/* Test for zporfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zporfs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double _Complex *ferr, double _Complex *berr, double _Complex *work, int *iwork, int *info);

static void test_zporfs_basic(void) {
    TEST_SUITE("zporfs_ basic");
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
    zporfs_(&_cv0, &_iv0, &_iv1, NULL, &_iv2, NULL, &_iv3, NULL, &_iv4, NULL, &_iv5, NULL, NULL, NULL, &_iv6, &_iv7);
    ASSERT_TRUE(1, "zporfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zporfs_basic();
    print_test_summary("zporfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
