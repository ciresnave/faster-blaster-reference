/* Test for strtri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void strtri_(char *uplo, char *diag, int *n, float *a, int *lda, int *info);

static void test_strtri_basic(void) {
    TEST_SUITE("strtri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char diag = 'N';
    int n = 0;
    float a[1] = {0};
    int lda = 1;
    int info = 0;

    strtri_(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_TRUE(info == 0, "strtri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_strtri_basic();
    print_test_summary("strtri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
