/* Test for sspsv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sspsv_(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info);

static void test_sspsv_basic(void) {
    TEST_SUITE("sspsv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    float ap[1] = {0};
    int ipiv[1] = {0};
    float b[1] = {0};
    int ldb = 1;
    int info = 0;

    sspsv_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "sspsv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sspsv_basic();
    print_test_summary("sspsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
