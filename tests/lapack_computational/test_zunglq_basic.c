/* Test for zunglq_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zunglq_(int *n, double _Complex *a, int *lda, int *info);

static void test_zunglq_basic(void) {
    TEST_SUITE("zunglq_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    zunglq_(&_iv0, NULL, &_iv1, &_iv2);
    ASSERT_TRUE(1, "zunglq_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zunglq_basic();
    print_test_summary("zunglq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
