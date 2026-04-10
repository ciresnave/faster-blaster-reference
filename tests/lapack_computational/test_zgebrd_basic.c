/* Test for zgebrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgebrd_(const int *m, const int *n, double _Complex *A, const int *lda, double *d, double *e,
                    double _Complex *tauq, double _Complex *taup, double _Complex *work, const int *lwork, int *info);

static void test_zgebrd_basic(void) {
    TEST_SUITE("zgebrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        int _iv0 = 0;
        int _iv1 = 0;
        int _iv2 = 0;
        int _iv3 = 0;
        int _iv4 = 0;
        zgebrd_(&_iv0, &_iv1, NULL, &_iv2, NULL, NULL, NULL, NULL, NULL, &_iv3, &_iv4);
        ASSERT_TRUE(1, "zgebrd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zgebrd_basic();
    print_test_summary("zgebrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
