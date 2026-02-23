/* Test for clacrm_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clacrm_(int *m, int *n, float _Complex *a, int *lda, float *b, int *ldb, float _Complex *c, int *ldc);

static void test_clacrm_basic(void) {
    TEST_SUITE("clacrm_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float b[1] = {0.0f};
    int ldb = 1;
    float _Complex c[1] = {0.0f};
    int ldc = 1;
        clacrm_(&m, &n, a, &lda, b, &ldb, c, &ldc);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "clacrm_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clacrm_basic();
    print_test_summary("clacrm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
