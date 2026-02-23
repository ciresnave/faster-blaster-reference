/* Test for dgeequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgeequ_(const int *m, const int *n, const double *A, const int *lda, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);

static void test_dgeequ_basic(void) {
    TEST_SUITE("dgeequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    double A[1] = {0.0};
    int lda = 1;
    double r[1] = {0.0};
    double c[1] = {0.0};
    double rowcnd[1] = {0.0};
    double colcnd[1] = {0.0};
    double amax[1] = {0.0};
    int info = 0;
        dgeequ_(&m, &n, A, &lda, r, c, rowcnd, colcnd, amax, &info);
    ASSERT_TRUE(info == 0, "dgeequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgeequ_basic();
    print_test_summary("dgeequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
