/* Test for cspsv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cspsv_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);

static void test_cspsv_basic(void) {
    TEST_SUITE("cspsv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    float _Complex ap[1] = {0.0f};
    int ipiv = 0;
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    int info = 0;
        cspsv_(&uplo, &n, &nrhs, ap, &ipiv, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "cspsv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cspsv_basic();
    print_test_summary("cspsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
