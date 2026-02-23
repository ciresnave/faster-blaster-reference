/* Test for clacpy_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clacpy_(char *uplo, int *m, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb);

static void test_clacpy_basic(void) {
    TEST_SUITE("clacpy_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int m = 0;
    int n = 0;
    int lda = 1;
    int ldb = 1;
        clacpy_(&uplo, &m, &n, NULL, &lda, NULL, &ldb);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "clacpy_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clacpy_basic();
    print_test_summary("clacpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
