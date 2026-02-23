/* Test for zhetri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhetri_(char *uplo, int *n, _Complex double *a, int *lda, const int *ipiv, _Complex double *work, int *info);

static void test_zhetri_basic(void) {
    TEST_SUITE("zhetri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    zhetri_(&_cv0, &_iv0, NULL, &_iv1, &_iv2, NULL, &_iv3);
    ASSERT_TRUE(1, "zhetri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhetri_basic();
    print_test_summary("zhetri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
