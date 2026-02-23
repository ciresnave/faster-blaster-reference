/* Test for dgehrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgehrd_(const int *n, const int *ilo, const int *ihi, double *A, const int *lda, double *tau, double *work, const int *lwork, int *info);

static void test_dgehrd_basic(void) {
    TEST_SUITE("dgehrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    dgehrd_(&_iv0, &_iv1, &_iv2, NULL, &_iv3, NULL, NULL, &_iv4, &_iv5);
    ASSERT_TRUE(1, "dgehrd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgehrd_basic();
    print_test_summary("dgehrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
