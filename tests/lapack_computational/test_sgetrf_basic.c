/* Test for sgetrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgetrf_(int *m, int *n, float *a, int *lda, int *ipiv, int *info);

static void test_sgetrf_basic(void) {
    TEST_SUITE("sgetrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    float a[1] = {0.0f};
    int lda = 1;
    int ipiv = 0;
    int info = 0;
        sgetrf_(&m, &n, a, &lda, &ipiv, &info);
    ASSERT_TRUE(info == 0, "sgetrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgetrf_basic();
    print_test_summary("sgetrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
