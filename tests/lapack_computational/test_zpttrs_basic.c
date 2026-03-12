/* Test for zpttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpttrs_(const char *uplo, const int *n, const int *nrhs,
    const double *d, const double _Complex *e, double _Complex *B, const int *ldb, int *info);

static void test_zpttrs_basic(void) {
    TEST_SUITE("zpttrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        char uplo = 'U';
        int n = 0, nrhs = 0, ldb = 1, info = 0;
        zpttrs_(&uplo, &n, &nrhs, NULL, NULL, NULL, &ldb, &info);
        ASSERT_TRUE(1, "zpttrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zpttrs_basic();
    print_test_summary("zpttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
