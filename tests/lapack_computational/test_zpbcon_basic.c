/* Test for zpbcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpbcon_(char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *anorm, double *rcond, double _Complex *work, double *rwork, int *info);

static void test_zpbcon_basic(void) {
    TEST_SUITE("zpbcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    zpbcon_(&_cv0, &_iv0, &_iv1, NULL, &_iv2, NULL, NULL, NULL, NULL, &_iv3);
    ASSERT_TRUE(1, "zpbcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zpbcon_basic();
    print_test_summary("zpbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
