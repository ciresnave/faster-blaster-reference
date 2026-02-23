/* Test for slarz_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slarz_(char *side, int *m, int *n, int *l, float *v, int *incv, float *tau, float *c, int *ldc, float *work);

static void test_slarz_basic(void) {
    TEST_SUITE("slarz_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char side = 'N';
    int m = 0;
    int n = 0;
    int l = 0;
    float v[1] = {0.0f};
    int incv = 0;
    float tau[1] = {0.0f};
    float c[1] = {0.0f};
    int ldc = 1;
    float work[1] = {0.0f};
        slarz_(&side, &m, &n, &l, v, &incv, tau, c, &ldc, work);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slarz_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slarz_basic();
    print_test_summary("slarz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
