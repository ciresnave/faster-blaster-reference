/* Test for stzrqf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void stzrqf_(int *m, int *n, float *a, int *lda, float *tau, int *info);

static void test_stzrqf_basic(void) {
    TEST_SUITE("stzrqf_ basic");
    TEST_CASE("Sets tau for non-trivial input (fails if stub)");
    {
        /* m=1 row, n=2 cols: TZ factorization should set tau[0] nonzero */
        /* Stub only sets info=0, leaving tau[0]=0 => test fails */
        int m = 1, n = 2, lda = 2, info = 0;
        float a[2] = {1.0f, 2.0f};
        float tau[1] = {0.0f};
        stzrqf_(&m, &n, a, &lda, tau, &info);
        ASSERT_TRUE(tau[0] != 0.0f, "stzrqf_ sets tau for non-trivial input (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_stzrqf_basic();
    print_test_summary("stzrqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
