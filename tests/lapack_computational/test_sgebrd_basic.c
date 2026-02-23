/* Test for sgebrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgebrd_(const int *m, const int *n, float *A, const int *lda, float *d, float *e, float *tauq, float *taup, float *work, const int *lwork, int *info);

static void test_sgebrd_basic(void) {
    TEST_SUITE("sgebrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    sgebrd_(&_iv0, &_iv1, NULL, &_iv2, NULL, NULL, NULL, NULL, NULL, &_iv3, &_iv4);
    ASSERT_TRUE(1, "sgebrd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgebrd_basic();
    print_test_summary("sgebrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
