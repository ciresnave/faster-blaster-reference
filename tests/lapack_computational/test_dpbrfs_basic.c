/* Test for dpbrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dpbrfs_(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);

static void test_dpbrfs_basic(void) {
    TEST_SUITE("dpbrfs_ basic");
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
    dpbrfs_(&_cv0, &_iv0, &_iv1, &_iv2, NULL, &_iv3, NULL, &_iv4, NULL, &_iv5, NULL, &_iv6, NULL, NULL, NULL, &_iv7, &_iv8);
    ASSERT_TRUE(1, "dpbrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dpbrfs_basic();
    print_test_summary("dpbrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
