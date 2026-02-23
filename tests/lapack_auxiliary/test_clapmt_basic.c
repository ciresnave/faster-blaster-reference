/* Test for clapmt_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clapmt_(int *forwrd, int *m, int *n, float _Complex *x, int *ldx, int *k);

static void test_clapmt_basic(void) {
    TEST_SUITE("clapmt_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int forwrd = 0;
    int m = 0;
    int n = 0;
    float _Complex x[1] = {0.0f};
    int ldx = 1;
    int k = 0;
        clapmt_(&forwrd, &m, &n, x, &ldx, &k);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "clapmt_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clapmt_basic();
    print_test_summary("clapmt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
