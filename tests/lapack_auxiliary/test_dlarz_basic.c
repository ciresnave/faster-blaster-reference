/* Test for dlarz_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlarz_(char *side, int *m, int *n, int *l, double *v, int *incv, double *tau, double *c, int *ldc, double *work);

static void test_dlarz_basic(void) {
    TEST_SUITE("dlarz_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char side = 'N';
    int m = 0;
    int n = 0;
    int l = 0;
    double v[1] = {0.0};
    int incv = 0;
    double tau[1] = {0.0};
    double c[1] = {0.0};
    int ldc = 1;
    double work[1] = {0.0};
        dlarz_(&side, &m, &n, &l, v, &incv, tau, c, &ldc, work);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlarz_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlarz_basic();
    print_test_summary("dlarz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
