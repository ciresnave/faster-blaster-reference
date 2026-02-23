/* Test for zlacpy_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlacpy_(char *uplo, int *m, int *n, float *a, int *lda, float *b, int *ldb);

static void test_zlacpy_basic(void) {
    TEST_SUITE("zlacpy_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int m = 0;
    int n = 0;
    float a[1] = {0.0f};
    int lda = 1;
    float b[1] = {0.0f};
    int ldb = 1;
        zlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlacpy_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlacpy_basic();
    print_test_summary("zlacpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
