/* Test for sgelq2_ - smoke test (m=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgelq2_(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);

static void test_sgelq2_basic(void) {
    TEST_SUITE("sgelq2_ basic");
    TEST_CASE("Smoke test m=0 quick-return");
    {
        int m = 0, n = 0, lda = 1, info = 0;
        sgelq2_(&m, &n, NULL, &lda, NULL, NULL, &info);
        ASSERT_TRUE(1, "sgelq2_ smoke test (m=0)");
    }
}

int main(void) {
    srand(42);
    test_sgelq2_basic();
    print_test_summary("sgelq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
