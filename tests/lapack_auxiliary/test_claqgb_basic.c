/* Test for claqgb_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void claqgb_(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, char *equed);

static void test_claqgb_basic(void) {
    TEST_SUITE("claqgb_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    int kl = 0;
    int ku = 0;
    float _Complex ab[1] = {0.0f};
    int ldab = 0;
    float r[1] = {0.0f};
    float c[1] = {0.0f};
    float rowcnd[1] = {0.0f};
    float colcnd[1] = {0.0f};
    float amax[1] = {0.0f};
    char equed = 'N';
        claqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, rowcnd, colcnd, amax, &equed);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "claqgb_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_claqgb_basic();
    print_test_summary("claqgb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
