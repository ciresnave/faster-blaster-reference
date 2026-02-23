/* Test for claqge_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void claqge_(int *m, int *n, float _Complex *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax, char *equed);

static void test_claqge_basic(void) {
    TEST_SUITE("claqge_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float r[1] = {0.0f};
    float c[1] = {0.0f};
    float rowcnd[1] = {0.0f};
    float colcnd[1] = {0.0f};
    float amax[1] = {0.0f};
    char equed = 'N';
        claqge_(&m, &n, a, &lda, r, c, rowcnd, colcnd, amax, &equed);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "claqge_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_claqge_basic();
    print_test_summary("claqge_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
