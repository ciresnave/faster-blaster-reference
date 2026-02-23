/* Test for zhpgvd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhpgvd_(int *n, double _Complex *a, int *lda, int *info);

static void test_zhpgvd_basic(void) {
    TEST_SUITE("zhpgvd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    int info = 0;
        zhpgvd_(&n, a, &lda, &info);
    ASSERT_TRUE(info == 0, "zhpgvd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhpgvd_basic();
    print_test_summary("zhpgvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
