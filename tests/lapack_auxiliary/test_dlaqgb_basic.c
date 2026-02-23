/* Test for dlaqgb_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlaqgb_(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, char *equed);

static void test_dlaqgb_basic(void) {
    TEST_SUITE("dlaqgb_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    int kl = 0;
    int ku = 0;
    double ab[1] = {0.0};
    int ldab = 0;
    double r[1] = {0.0};
    double c[1] = {0.0};
    double rowcnd[1] = {0.0};
    double colcnd[1] = {0.0};
    double amax[1] = {0.0};
    char equed = 'N';
        dlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, rowcnd, colcnd, amax, &equed);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlaqgb_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlaqgb_basic();
    print_test_summary("dlaqgb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
