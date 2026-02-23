/* Test for zhpevx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhpevx_(int *n, double _Complex *a, int *lda, int *info);

static void test_zhpevx_basic(void) {
    TEST_SUITE("zhpevx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    int info = 0;
        zhpevx_(&n, a, &lda, &info);
    ASSERT_TRUE(info == 0, "zhpevx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhpevx_basic();
    print_test_summary("zhpevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
