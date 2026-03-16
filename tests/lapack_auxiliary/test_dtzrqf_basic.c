/* Test for dtzrqf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dtzrqf_(int *m, int *n, double *a, int *lda, double *tau, int *info);

static void test_dtzrqf_basic(void) {
    TEST_SUITE("dtzrqf_ basic");
    TEST_CASE("Sets tau for non-trivial input (fails if stub)");
    {
        /* m=1 row, n=2 cols: TZ factorization should set tau[0] nonzero */
        /* Stub only sets info=0, leaving tau[0]=0 => test fails */
        int m = 1, n = 2, lda = 2, info = 0;
        double a[2] = {1.0, 2.0};
        double tau[1] = {0.0};
        dtzrqf_(&m, &n, a, &lda, tau, &info);
        ASSERT_TRUE(tau[0] != 0.0, "dtzrqf_ sets tau for non-trivial input (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_dtzrqf_basic();
    print_test_summary("dtzrqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
