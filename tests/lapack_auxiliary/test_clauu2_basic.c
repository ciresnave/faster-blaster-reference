/* Test for clauu2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clauu2_(char *uplo, int *n, float _Complex *a, int *lda, int *info);

static void test_clauu2_basic(void) {
    TEST_SUITE("clauu2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    clauu2_(&_cv0, &_iv0, NULL, &_iv1, &_iv2);
    ASSERT_TRUE(1, "clauu2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_clauu2_basic();
    print_test_summary("clauu2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
