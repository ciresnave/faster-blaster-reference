/* Test for zpbsv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpbsv_(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb, int *info);

static void test_zpbsv_basic(void) {
    TEST_SUITE("zpbsv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int kd = 0;
    int nrhs = 0;
    double _Complex ab[1] = {0.0};
    int ldab = 0;
    double _Complex b[1] = {0.0};
    int ldb = 1;
    int info = 0;
        zpbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "zpbsv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zpbsv_basic();
    print_test_summary("zpbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
