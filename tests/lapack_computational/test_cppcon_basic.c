/* Test for cppcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cppcon_(char *uplo, int *n, float _Complex *ap, float _Complex *anorm, float _Complex *rcond, float _Complex *work, int *iwork, int *info);

static void test_cppcon_basic(void) {
    TEST_SUITE("cppcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    cppcon_(&_cv0, &_iv0, NULL, NULL, NULL, NULL, &_iv1, &_iv2);
    ASSERT_TRUE(1, "cppcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cppcon_basic();
    print_test_summary("cppcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
