/* Test for zpptrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpptrs_(const char *uplo, const int *n, const int *nrhs, const double _Complex *ap, double _Complex *b, const int *ldb, int *info);

static void test_zpptrs_basic(void) {
    TEST_SUITE("zpptrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    double _Complex ap[1] = {0.0};
    double _Complex b[1] = {0.0};
    int ldb = 1;
    int info = 0;
        zpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "zpptrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zpptrs_basic();
    print_test_summary("zpptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
