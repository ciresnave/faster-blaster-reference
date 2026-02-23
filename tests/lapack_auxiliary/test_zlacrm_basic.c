/* Test for zlacrm_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlacrm_(int *m, int *n, double _Complex *a, int *lda, double *b, int *ldb, double _Complex *c, int *ldc);

static void test_zlacrm_basic(void) {
    TEST_SUITE("zlacrm_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double b[1] = {0.0};
    int ldb = 1;
    double _Complex c[1] = {0.0};
    int ldc = 1;
        zlacrm_(&m, &n, a, &lda, b, &ldb, c, &ldc);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlacrm_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlacrm_basic();
    print_test_summary("zlacrm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
