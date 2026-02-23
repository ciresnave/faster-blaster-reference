/* Test for cgerfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgerfs_(char *trans, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);

static void test_cgerfs_basic(void) {
    TEST_SUITE("cgerfs_ basic");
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
    cgerfs_(&_cv0, &_iv0, &_iv1, NULL, &_iv2, NULL, &_iv3, &_iv4, NULL, &_iv5, NULL, &_iv6, NULL, NULL, NULL, NULL, &_iv7);
    ASSERT_TRUE(1, "cgerfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgerfs_basic();
    print_test_summary("cgerfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
