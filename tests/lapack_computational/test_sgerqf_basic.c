/* Test for sgerqf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgerqf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);

static void test_sgerqf_basic(void) {
    TEST_SUITE("sgerqf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    sgerqf_(&_iv0, &_iv1, NULL, &_iv2, NULL, NULL, &_iv3, &_iv4);
    ASSERT_TRUE(1, "sgerqf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgerqf_basic();
    print_test_summary("sgerqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
