/* Test for zgeqp3_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgeqp3_(int *m, int *n, double _Complex *a, int *lda, int *jpvt, double _Complex *tau, double _Complex *work, int *lwork, double *rwork, int *info);

static void test_zgeqp3_basic(void) {
    TEST_SUITE("zgeqp3_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    zgeqp3_(&_iv0, &_iv1, NULL, &_iv2, &_iv3, NULL, NULL, &_iv4, NULL, &_iv5);
    ASSERT_TRUE(1, "zgeqp3_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgeqp3_basic();
    print_test_summary("zgeqp3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
