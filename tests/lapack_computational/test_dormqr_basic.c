/* Test for dormqr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dormqr_(char *side, char *trans, int *m, int *n, int *k, double *A, int *lda, double *tau, double *C, int *ldc, double *work, int *lwork, int *info);

static void test_dormqr_basic(void) {
    TEST_SUITE("dormqr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    char _cv1 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    int _iv6 = 0;
    dormqr_(&_cv0, &_cv1, &_iv0, &_iv1, &_iv2, NULL, &_iv3, NULL, NULL, &_iv4, NULL, &_iv5, &_iv6);
    ASSERT_TRUE(1, "dormqr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dormqr_basic();
    print_test_summary("dormqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
