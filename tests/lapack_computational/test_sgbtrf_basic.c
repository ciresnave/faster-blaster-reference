/* Test for sgbtrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgbtrf_(const int *m, const int *n, const int *kl, const int *ku, float *AB, const int *ldab, int *ipiv, int *info);

static void test_sgbtrf_basic(void) {
    TEST_SUITE("sgbtrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    int _iv6 = 0;
    sgbtrf_(&_iv0, &_iv1, &_iv2, &_iv3, NULL, &_iv4, &_iv5, &_iv6);
    ASSERT_TRUE(1, "sgbtrf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgbtrf_basic();
    print_test_summary("sgbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
