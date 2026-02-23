/* Test for zpbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const double _Complex *ab, const int *ldab, double _Complex *b, const int *ldb, int *info);

static void test_zpbtrs_basic(void) {
    TEST_SUITE("zpbtrs_ basic");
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
        zpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "zpbtrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zpbtrs_basic();
    print_test_summary("zpbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
