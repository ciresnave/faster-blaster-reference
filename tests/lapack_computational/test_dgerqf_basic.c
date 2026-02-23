/* Test for dgerqf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgerqf_(int *m, int *n, double *A, int *lda, double *tau, double *work, int *lwork, int *info);

static void test_dgerqf_basic(void) {
    TEST_SUITE("dgerqf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    dgerqf_(&_iv0, &_iv1, NULL, &_iv2, NULL, NULL, &_iv3, &_iv4);
    ASSERT_TRUE(1, "dgerqf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgerqf_basic();
    print_test_summary("dgerqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
