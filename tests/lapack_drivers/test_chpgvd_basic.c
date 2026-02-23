/* Test for chpgvd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void chpgvd_(int *n, float _Complex *a, int *lda, int *info);

static void test_chpgvd_basic(void) {
    TEST_SUITE("chpgvd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    int info = 0;
        chpgvd_(&n, a, &lda, &info);
    ASSERT_TRUE(info == 0, "chpgvd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_chpgvd_basic();
    print_test_summary("chpgvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
