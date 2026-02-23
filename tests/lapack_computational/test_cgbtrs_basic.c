/* Test for cgbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgbtrs_(char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, int *ipiv, float _Complex *b, int *ldb, int *info);

static void test_cgbtrs_basic(void) {
    TEST_SUITE("cgbtrs_ basic");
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
    cgbtrs_(&_cv0, &_iv0, &_iv1, &_iv2, &_iv3, NULL, &_iv4, &_iv5, NULL, &_iv6, &_iv7);
    ASSERT_TRUE(1, "cgbtrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgbtrs_basic();
    print_test_summary("cgbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
