/* Test for dlarge_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlarge_(int *n, double *a, int *lda, int *iseed, double *work, int *info);

static void test_dlarge_basic(void) {
    TEST_SUITE("dlarge_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double a[1] = {0.0};
    int lda = 1;
    int iseed = 0;
    double work[1] = {0.0};
    int info = 0;
        dlarge_(&n, a, &lda, &iseed, work, &info);
    ASSERT_TRUE(info == 0, "dlarge_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlarge_basic();
    print_test_summary("dlarge_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
