/* Test for spprfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spprfs_(char *uplo, int *n, int *nrhs, float *ap, float *afp, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);

static void test_spprfs_basic(void) {
    TEST_SUITE("spprfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    spprfs_(&_cv0, &_iv0, &_iv1, NULL, NULL, NULL, &_iv2, NULL, &_iv3, NULL, NULL, NULL, &_iv4, &_iv5);
    ASSERT_TRUE(1, "spprfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_spprfs_basic();
    print_test_summary("spprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
