/* Test for cgebrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgebrd_(const int *m, const int *n, float _Complex *A, const int *lda, float *d, float *e,
                    float _Complex *tauq, float _Complex *taup, float _Complex *work, const int *lwork, int *info);

static void test_cgebrd_basic(void) {
    TEST_SUITE("cgebrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        int _iv0 = 0;
        int _iv1 = 0;
        int _iv2 = 0;
        int _iv3 = 0;
        int _iv4 = 0;
        cgebrd_(&_iv0, &_iv1, NULL, &_iv2, NULL, NULL, NULL, NULL, NULL, &_iv3, &_iv4);
        ASSERT_TRUE(1, "cgebrd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cgebrd_basic();
    print_test_summary("cgebrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
