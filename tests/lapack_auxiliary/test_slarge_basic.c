/* Test for slarge_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slarge_(int *n, float *a, int *lda, int *iseed, float *work, int *info);

static void test_slarge_basic(void) {
    TEST_SUITE("slarge_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float a[1] = {0.0f};
    int lda = 1;
    int iseed = 0;
    float work[1] = {0.0f};
    int info = 0;
        slarge_(&n, a, &lda, &iseed, work, &info);
    ASSERT_TRUE(info == 0, "slarge_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slarge_basic();
    print_test_summary("slarge_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
