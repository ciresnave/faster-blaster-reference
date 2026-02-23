/* Test for zlaqgb_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlaqgb_(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, char *equed);

static void test_zlaqgb_basic(void) {
    TEST_SUITE("zlaqgb_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    int kl = 0;
    int ku = 0;
    double _Complex ab[1] = {0.0};
    int ldab = 0;
    double r[1] = {0.0};
    double c[1] = {0.0};
    double rowcnd[1] = {0.0};
    double colcnd[1] = {0.0};
    double amax[1] = {0.0};
    char equed = 'N';
        zlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, rowcnd, colcnd, amax, &equed);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlaqgb_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlaqgb_basic();
    print_test_summary("zlaqgb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
