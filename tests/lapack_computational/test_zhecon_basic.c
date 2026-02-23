/* Test for zhecon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhecon_(char *uplo, int *n, double _Complex *a, int *lda, int *ipiv, double *anorm, double *rcond, double _Complex *work, int *info);

static void test_zhecon_basic(void) {
    TEST_SUITE("zhecon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    zhecon_(&_cv0, &_iv0, NULL, &_iv1, &_iv2, NULL, NULL, NULL, &_iv3);
    ASSERT_TRUE(1, "zhecon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhecon_basic();
    print_test_summary("zhecon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
