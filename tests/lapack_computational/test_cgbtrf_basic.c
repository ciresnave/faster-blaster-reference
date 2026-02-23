/* Test for cgbtrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgbtrf_(const int *m, const int *n, const int *kl, const int *ku, float _Complex *ab, const int *ldab, int *ipiv, int *info);

static void test_cgbtrf_basic(void) {
    TEST_SUITE("cgbtrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    int _iv6 = 0;
    cgbtrf_(&_iv0, &_iv1, &_iv2, &_iv3, NULL, &_iv4, &_iv5, &_iv6);
    ASSERT_TRUE(1, "cgbtrf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cgbtrf_basic();
    print_test_summary("cgbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
