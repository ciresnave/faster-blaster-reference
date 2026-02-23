/* Test for zppsv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zppsv_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info);

static void test_zppsv_basic(void) {
    TEST_SUITE("zppsv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    double _Complex ap[1] = {0.0};
    double _Complex b[1] = {0.0};
    int ldb = 1;
    int info = 0;
        zppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "zppsv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zppsv_basic();
    print_test_summary("zppsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
