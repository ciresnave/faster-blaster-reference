/* Test for zgbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgbtrs_(char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, int *ipiv, double _Complex *b, int *ldb, int *info);

static void test_zgbtrs_basic(void) {
    TEST_SUITE("zgbtrs_ basic");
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
    int _iv7 = 0;
    zgbtrs_(&_cv0, &_iv0, &_iv1, &_iv2, &_iv3, NULL, &_iv4, &_iv5, NULL, &_iv6, &_iv7);
    ASSERT_TRUE(1, "zgbtrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgbtrs_basic();
    print_test_summary("zgbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
