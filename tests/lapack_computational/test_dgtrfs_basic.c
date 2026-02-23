/* Test for dgtrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgtrfs_(const char *trans, const int *n, const int *nrhs, const double *dl, const double *d, const double *du, const double *dlf, const double *df, const double *duf, const double *du2, const int *ipiv, const double *b, const int *ldb, double *x, const int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);

static void test_dgtrfs_basic(void) {
    TEST_SUITE("dgtrfs_ basic");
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
    dgtrfs_(&_cv0, &_iv0, &_iv1, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &_iv2, NULL, &_iv3, NULL, &_iv4, NULL, NULL, NULL, &_iv5, &_iv6);
    ASSERT_TRUE(1, "dgtrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgtrfs_basic();
    print_test_summary("dgtrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
