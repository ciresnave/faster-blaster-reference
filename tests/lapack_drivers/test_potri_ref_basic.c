/* Test for spotri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spotri_(char *uplo, int *n, float *a, int *lda, int *info);

static void test_spotri_basic(void) {
    TEST_SUITE("spotri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    float a[1] = {0};
    int lda = 1;
    int info = 0;

    spotri_(&uplo, &n, a, &lda, &info);
    ASSERT_TRUE(info == 0, "spotri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_spotri_basic();
    print_test_summary("spotri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
