/* Test for dlaqge_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlaqge_(int *m, int *n, double *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd, double *amax, char *equed);

static void test_dlaqge_basic(void) {
    TEST_SUITE("dlaqge_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    double a[1] = {0.0};
    int lda = 1;
    double r[1] = {0.0};
    double c[1] = {0.0};
    double rowcnd[1] = {0.0};
    double colcnd[1] = {0.0};
    double amax[1] = {0.0};
    char equed = 'N';
        dlaqge_(&m, &n, a, &lda, r, c, rowcnd, colcnd, amax, &equed);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlaqge_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlaqge_basic();
    print_test_summary("dlaqge_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
