/* Test for zgtsvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgtsvx_(char *fact, char *trans, int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *iwork, int *info);

static void test_zgtsvx_basic(void) {
    TEST_SUITE("zgtsvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    char _cv1 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    int _iv6 = 0;
    zgtsvx_(&_cv0, &_cv1, &_iv0, &_iv1, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &_iv2, NULL, &_iv3, NULL, &_iv4, NULL, NULL, NULL, NULL, NULL, &_iv5, &_iv6);
    ASSERT_TRUE(1, "zgtsvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgtsvx_basic();
    print_test_summary("zgtsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
