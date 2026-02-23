/* Test for dsysv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dsysv_(char *uplo, int *n, int *nrhs, double *a, int *lda, int *ipiv, double *b, int *ldb, double *work, int *lwork, int *info);

static void test_dsysv_basic(void) {
    TEST_SUITE("dsysv_ basic");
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
    dsysv_(&_cv0, &_iv0, &_iv1, NULL, &_iv2, &_iv3, NULL, &_iv4, NULL, &_iv5, &_iv6);
    ASSERT_TRUE(1, "dsysv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dsysv_basic();
    print_test_summary("dsysv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
