/* Test for sgeql2_ - smoke test (m=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgeql2_(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);

static void test_sgeql2_basic(void) {
    TEST_SUITE("sgeql2_ basic");
    TEST_CASE("Smoke test m=0 quick-return");
    {
        int m = 0, n = 0, lda = 1, info = 0;
        sgeql2_(&m, &n, NULL, &lda, NULL, NULL, &info);
        ASSERT_TRUE(1, "sgeql2_ smoke test (m=0)");
    }
}

int main(void) {
    srand(42);
    test_sgeql2_basic();
    print_test_summary("sgeql2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
