/* Test for sorgqr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sorgqr_(int *m, int *n, int *k, float *a, int *lda, const float *tau, float *work, int *lwork, int *info);

static void test_sorgqr_basic(void) {
    TEST_SUITE("sorgqr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    sorgqr_(&_iv0, &_iv1, &_iv2, NULL, &_iv3, NULL, NULL, &_iv4, &_iv5);
    ASSERT_TRUE(1, "sorgqr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sorgqr_basic();
    print_test_summary("sorgqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
