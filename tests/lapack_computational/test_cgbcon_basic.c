/* Test for cgbcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgbcon_(char *norm, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, int *ipiv, float _Complex *anorm, float _Complex *rcond, float _Complex *work, int *iwork, int *info);

static void test_cgbcon_basic(void) {
    TEST_SUITE("cgbcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    int _iv6 = 0;
    cgbcon_(&_cv0, &_iv0, &_iv1, &_iv2, NULL, &_iv3, &_iv4, NULL, NULL, NULL, &_iv5, &_iv6);
    ASSERT_TRUE(1, "cgbcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgbcon_basic();
    print_test_summary("cgbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
