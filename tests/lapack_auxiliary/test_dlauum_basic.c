/* Test for dlauum_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlauum_(char *uplo, int *n, double *a, int *lda, int *info);

static void test_dlauum_basic(void) {
    TEST_SUITE("dlauum_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    double a[1] = {0.0};
    int lda = 1;
    int info = 0;
        dlauum_(&uplo, &n, a, &lda, &info);
    ASSERT_TRUE(info == 0, "dlauum_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlauum_basic();
    print_test_summary("dlauum_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
