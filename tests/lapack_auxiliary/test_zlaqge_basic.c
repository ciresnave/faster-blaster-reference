/* Test for zlaqge_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlaqge_(int *m, int *n, double _Complex *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd, double *amax, char *equed);

static void test_zlaqge_basic(void) {
    TEST_SUITE("zlaqge_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double r[1] = {0.0};
    double c[1] = {0.0};
    double rowcnd[1] = {0.0};
    double colcnd[1] = {0.0};
    double amax[1] = {0.0};
    char equed = 'N';
        zlaqge_(&m, &n, a, &lda, r, c, rowcnd, colcnd, amax, &equed);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlaqge_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlaqge_basic();
    print_test_summary("zlaqge_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
