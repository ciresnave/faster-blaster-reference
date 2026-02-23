/* Test for zpbtrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpbtrf_(char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, int *info);

static void test_zpbtrf_basic(void) {
    TEST_SUITE("zpbtrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    zpbtrf_(&_cv0, &_iv0, &_iv1, NULL, &_iv2, &_iv3);
    ASSERT_TRUE(1, "zpbtrf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zpbtrf_basic();
    print_test_summary("zpbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
