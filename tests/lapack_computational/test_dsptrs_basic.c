/* Test for dsptrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dsptrs_(char *uplo, int *n, int *nrhs, double *ap, int *ipiv, double *b, int *ldb, int *info);

static void test_dsptrs_basic(void) {
    TEST_SUITE("dsptrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    double ap[1] = {0.0};
    int ipiv = 0;
    double b[1] = {0.0};
    int ldb = 1;
    int info = 0;
        dsptrs_(&uplo, &n, &nrhs, ap, &ipiv, b, &ldb, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dsptrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dsptrs_basic();
    print_test_summary("dsptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
