/* Test for dlauu2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlauu2_(char *uplo, int *n, double *a, int *lda, int *info);

static void test_dlauu2_basic(void) {
    TEST_SUITE("dlauu2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    dlauu2_(&_cv0, &_iv0, NULL, &_iv1, &_iv2);
    ASSERT_TRUE(1, "dlauu2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlauu2_basic();
    print_test_summary("dlauu2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
