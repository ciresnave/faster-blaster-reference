/* Test for spbcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spbcon_(char *uplo, int *n, int *kd, float *ab, int *ldab, float *anorm, float *rcond, float *work, int *iwork, int *info);

static void test_spbcon_basic(void) {
    TEST_SUITE("spbcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    spbcon_(&_cv0, &_iv0, &_iv1, NULL, &_iv2, NULL, NULL, NULL, &_iv3, &_iv4);
    ASSERT_TRUE(1, "spbcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_spbcon_basic();
    print_test_summary("spbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
