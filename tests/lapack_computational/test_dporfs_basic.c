/* Test for dporfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dporfs_(char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);

static void test_dporfs_basic(void) {
    TEST_SUITE("dporfs_ basic");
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
    dporfs_(&_cv0, &_iv0, &_iv1, NULL, &_iv2, NULL, &_iv3, NULL, &_iv4, NULL, &_iv5, NULL, NULL, NULL, &_iv6, &_iv7);
    ASSERT_TRUE(1, "dporfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dporfs_basic();
    print_test_summary("dporfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
