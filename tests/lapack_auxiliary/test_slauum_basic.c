/* Test for slauum_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slauum_(char *uplo, int *n, float *a, int *lda, int *info);

static void test_slauum_basic(void) {
    TEST_SUITE("slauum_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    float a[1] = {0.0f};
    int lda = 1;
    int info = 0;
        slauum_(&uplo, &n, a, &lda, &info);
    ASSERT_TRUE(info == 0, "slauum_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slauum_basic();
    print_test_summary("slauum_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
