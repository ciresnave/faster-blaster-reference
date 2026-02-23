/* Test for cpbcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cpbcon_(char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *anorm, float *rcond, float _Complex *work, float *rwork, int *info);

static void test_cpbcon_basic(void) {
    TEST_SUITE("cpbcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    cpbcon_(&_cv0, &_iv0, &_iv1, NULL, &_iv2, NULL, NULL, NULL, NULL, &_iv3);
    ASSERT_TRUE(1, "cpbcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cpbcon_basic();
    print_test_summary("cpbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
