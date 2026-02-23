/* Test for dlagtf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlagtf_(int *n, double *a, double *lambda, double *b, double *c, double *tol, double *d, int *in, int *info);

static void test_dlagtf_basic(void) {
    TEST_SUITE("dlagtf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double a[1] = {0.0};
    double lambda[1] = {0.0};
    double b[1] = {0.0};
    double c[1] = {0.0};
    double tol[1] = {0.0};
    double d[1] = {0.0};
    int in = 0;
    int info = 0;
        dlagtf_(&n, a, lambda, b, c, tol, d, &in, &info);
    ASSERT_TRUE(info == 0, "dlagtf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlagtf_basic();
    print_test_summary("dlagtf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
