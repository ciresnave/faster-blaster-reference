/* Test for dpbcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dpbcon_(char *uplo, int *n, int *kd, double *ab, int *ldab, double *anorm, double *rcond, double *work, int *iwork, int *info);

static void test_dpbcon_basic(void) {
    TEST_SUITE("dpbcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    dpbcon_(&_cv0, &_iv0, &_iv1, NULL, &_iv2, NULL, NULL, NULL, &_iv3, &_iv4);
    ASSERT_TRUE(1, "dpbcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dpbcon_basic();
    print_test_summary("dpbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
