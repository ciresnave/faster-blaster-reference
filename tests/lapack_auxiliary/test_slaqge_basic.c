/* Test for slaqge_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slaqge_(int *m, int *n, float *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax, char *equed);

static void test_slaqge_basic(void) {
    TEST_SUITE("slaqge_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    float a[1] = {0.0f};
    int lda = 1;
    float r[1] = {0.0f};
    float c[1] = {0.0f};
    float rowcnd[1] = {0.0f};
    float colcnd[1] = {0.0f};
    float amax[1] = {0.0f};
    char equed = 'N';
        slaqge_(&m, &n, a, &lda, r, c, rowcnd, colcnd, amax, &equed);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slaqge_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slaqge_basic();
    print_test_summary("slaqge_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
