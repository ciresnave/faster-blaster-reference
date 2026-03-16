/* Test for sgetri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgetri_(int *n, float *a, int *lda, const int *ipiv, float *work, int *lwork, int *info);

static void test_sgetri_basic(void) {
    TEST_SUITE("sgetri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float a[1] = {0};
    int lda = 1;
    int ipiv = 0;
    float work[1] = {0};
    int lwork = 1;
    int info = 0;

    sgetri_(&n, a, &lda, &ipiv, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "sgetri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgetri_basic();
    print_test_summary("sgetri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
