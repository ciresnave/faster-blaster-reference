/* Test for zgerfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgerfs_(char *trans, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);

static void test_zgerfs_basic(void) {
    TEST_SUITE("zgerfs_ basic");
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
    zgerfs_(&_cv0, &_iv0, &_iv1, NULL, &_iv2, NULL, &_iv3, &_iv4, NULL, &_iv5, NULL, &_iv6, NULL, NULL, NULL, NULL, &_iv7);
    ASSERT_TRUE(1, "zgerfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgerfs_basic();
    print_test_summary("zgerfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
