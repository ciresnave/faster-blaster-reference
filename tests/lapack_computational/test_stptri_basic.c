/* Test for stptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stptri_(char *uplo, char *diag, int *n, float *ap, int *info);

static void test_stptri_basic(void) {
    TEST_SUITE("stptri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    char _cv1 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    stptri_(&_cv0, &_cv1, &_iv0, NULL, &_iv1);
    ASSERT_TRUE(1, "stptri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stptri_basic();
    print_test_summary("stptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
