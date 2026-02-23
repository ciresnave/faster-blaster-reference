/* Test for dlatrz_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlatrz_(int *m, int *n, int *l, double *a, int *lda, double *tau, double *work);

static void test_dlatrz_basic(void) {
    TEST_SUITE("dlatrz_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    int l = 0;
    double a[1] = {0.0};
    int lda = 1;
    double tau[1] = {0.0};
    double work[1] = {0.0};
        dlatrz_(&m, &n, &l, a, &lda, tau, work);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlatrz_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlatrz_basic();
    print_test_summary("dlatrz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
