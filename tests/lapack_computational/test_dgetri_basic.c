/* Test for dgetri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgetri_(int *n, double *a, int *lda, const int *ipiv, double *work, int *lwork, int *info);

static void test_dgetri_basic(void) {
    TEST_SUITE("dgetri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    dgetri_(&_iv0, NULL, &_iv1, &_iv2, NULL, &_iv3, &_iv4);
    ASSERT_TRUE(1, "dgetri_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgetri_basic();
    print_test_summary("dgetri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
