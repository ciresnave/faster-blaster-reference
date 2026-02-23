/* Test for zlauum_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlauum_(char *uplo, int *n, double _Complex *a, int *lda, int *info);

static void test_zlauum_basic(void) {
    TEST_SUITE("zlauum_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    int info = 0;
        zlauum_(&uplo, &n, a, &lda, &info);
    ASSERT_TRUE(info == 0, "zlauum_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlauum_basic();
    print_test_summary("zlauum_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
