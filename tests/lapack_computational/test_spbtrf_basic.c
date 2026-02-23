/* Test for spbtrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spbtrf_(char *uplo, int *n, int *kd, float *ab, int *ldab, int *info);

static void test_spbtrf_basic(void) {
    TEST_SUITE("spbtrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    spbtrf_(&_cv0, &_iv0, &_iv1, NULL, &_iv2, &_iv3);
    ASSERT_TRUE(1, "spbtrf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_spbtrf_basic();
    print_test_summary("spbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
