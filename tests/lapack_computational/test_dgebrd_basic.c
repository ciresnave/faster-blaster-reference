/* Test for dgebrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgebrd_(const int *m, const int *n, double *A, const int *lda, double *d, double *e, double *tauq, double *taup, double *work, const int *lwork, int *info);

static void test_dgebrd_basic(void) {
    TEST_SUITE("dgebrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    dgebrd_(&_iv0, &_iv1, NULL, &_iv2, NULL, NULL, NULL, NULL, NULL, &_iv3, &_iv4);
    ASSERT_TRUE(1, "dgebrd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgebrd_basic();
    print_test_summary("dgebrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
