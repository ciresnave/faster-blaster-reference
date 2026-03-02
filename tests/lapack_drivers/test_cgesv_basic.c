/* Test for cgesv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgesv_(int *n, int *nrhs, _Complex float *a, int *lda, int *ipiv, _Complex float *b, int *ldb, int *info);

static void test_cgesv_basic(void) {
    TEST_SUITE("cgesv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int nrhs = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    int ipiv = 0;
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    int info = 0;
        cgesv_(&n, &nrhs, a, &lda, &ipiv, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "cgesv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgesv_basic();
    print_test_summary("cgesv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
