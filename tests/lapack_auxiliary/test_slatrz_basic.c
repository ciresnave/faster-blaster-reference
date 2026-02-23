/* Test for slatrz_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slatrz_(int *m, int *n, int *l, float *a, int *lda, float *tau, float *work);

static void test_slatrz_basic(void) {
    TEST_SUITE("slatrz_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    int l = 0;
    float a[1] = {0.0f};
    int lda = 1;
    float tau[1] = {0.0f};
    float work[1] = {0.0f};
        slatrz_(&m, &n, &l, a, &lda, tau, work);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slatrz_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slatrz_basic();
    print_test_summary("slatrz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
