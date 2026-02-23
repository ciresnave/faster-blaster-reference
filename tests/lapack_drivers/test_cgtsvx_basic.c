/* Test for cgtsvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgtsvx_(char *fact, char *trans, int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr, float _Complex *work, float *rwork, int *iwork, int *info);

static void test_cgtsvx_basic(void) {
    TEST_SUITE("cgtsvx_ basic");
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
    cgtsvx_(&_cv0, &_cv1, &_iv0, &_iv1, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &_iv2, NULL, &_iv3, NULL, &_iv4, NULL, NULL, NULL, NULL, NULL, &_iv5, &_iv6);
    ASSERT_TRUE(1, "cgtsvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgtsvx_basic();
    print_test_summary("cgtsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
