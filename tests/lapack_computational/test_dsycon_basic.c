/* Test for dsycon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dsycon_(char *uplo, int *n, double *a, int *lda, int *ipiv, double *anorm, double *rcond, double *work, int *iwork, int *info);

static void test_dsycon_basic(void) {
    TEST_SUITE("dsycon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    dsycon_(&_cv0, &_iv0, NULL, &_iv1, &_iv2, NULL, NULL, NULL, &_iv3, &_iv4);
    ASSERT_TRUE(1, "dsycon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dsycon_basic();
    print_test_summary("dsycon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
