/* Test for dormbr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dormbr_(const int *m, const int *n, double *A, const int *lda, double *work, const int *lwork, int *info);

static void test_dormbr_basic(void) {
    TEST_SUITE("dormbr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    double A[1] = {0.0};
    int lda = 1;
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;
        dormbr_(&m, &n, A, &lda, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "dormbr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dormbr_basic();
    print_test_summary("dormbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
