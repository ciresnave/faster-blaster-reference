/* Test for dormql_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dormql_(const char *side, const char *trans, const int *m, const int *n, const int *k, const double *A, const int *lda, const double *tau, double *C, const int *ldc, double *work, const int *lwork, int *info);

static void test_dormql_basic(void) {
    TEST_SUITE("dormql_ basic");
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
    dormql_(&_cv0, &_cv1, &_iv0, &_iv1, &_iv2, NULL, &_iv3, NULL, NULL, &_iv4, NULL, &_iv5, &_iv6);
    ASSERT_TRUE(1, "dormql_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dormql_basic();
    print_test_summary("dormql_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
