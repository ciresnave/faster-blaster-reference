/* Test for dpptrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dpptrs_(const char *uplo, const int *n, const int *nrhs, const double *ap, double *b, const int *ldb, int *info);

static void test_dpptrs_basic(void) {
    TEST_SUITE("dpptrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    double ap[1] = {0.0};
    double b[1] = {0.0};
    int ldb = 1;
    int info = 0;
        dpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "dpptrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dpptrs_basic();
    print_test_summary("dpptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
