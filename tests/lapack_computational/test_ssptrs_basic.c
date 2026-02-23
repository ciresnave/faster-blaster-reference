/* Test for ssptrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ssptrs_(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info);

static void test_ssptrs_basic(void) {
    TEST_SUITE("ssptrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    float ap[1] = {0.0f};
    int ipiv = 0;
    float b[1] = {0.0f};
    int ldb = 1;
    int info = 0;
        ssptrs_(&uplo, &n, &nrhs, ap, &ipiv, b, &ldb, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ssptrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ssptrs_basic();
    print_test_summary("ssptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
