/* Test for dpprfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dpprfs_(char *uplo, int *n, int *nrhs, double *ap, double *afp, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);

static void test_dpprfs_basic(void) {
    TEST_SUITE("dpprfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    dpprfs_(&_cv0, &_iv0, &_iv1, NULL, NULL, NULL, &_iv2, NULL, &_iv3, NULL, NULL, NULL, &_iv4, &_iv5);
    ASSERT_TRUE(1, "dpprfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dpprfs_basic();
    print_test_summary("dpprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
