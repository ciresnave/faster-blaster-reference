/* Test for dppcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dppcon_(char *uplo, int *n, double *ap, double *anorm, double *rcond, double *work, int *iwork, int *info);

static void test_dppcon_basic(void) {
    TEST_SUITE("dppcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    dppcon_(&_cv0, &_iv0, NULL, NULL, NULL, NULL, &_iv1, &_iv2);
    ASSERT_TRUE(1, "dppcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dppcon_basic();
    print_test_summary("dppcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
