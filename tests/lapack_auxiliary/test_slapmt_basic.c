/* Test for slapmt_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slapmt_(int *forwrd, int *m, int *n, float *x, int *ldx, int *k);

static void test_slapmt_basic(void) {
    TEST_SUITE("slapmt_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int forwrd = 0;
    int m = 0;
    int n = 0;
    float x[1] = {0.0f};
    int ldx = 1;
    int k = 0;
        slapmt_(&forwrd, &m, &n, x, &ldx, &k);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slapmt_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slapmt_basic();
    print_test_summary("slapmt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
