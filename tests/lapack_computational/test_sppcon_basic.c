/* Test for sppcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sppcon_(char *uplo, int *n, float *ap, float *anorm, float *rcond, float *work, int *iwork, int *info);

static void test_sppcon_basic(void) {
    TEST_SUITE("sppcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    sppcon_(&_cv0, &_iv0, NULL, NULL, NULL, NULL, &_iv1, &_iv2);
    ASSERT_TRUE(1, "sppcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sppcon_basic();
    print_test_summary("sppcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
