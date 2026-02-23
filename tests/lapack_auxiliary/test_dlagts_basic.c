/* Test for dlagts_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlagts_(int *job, int *n, double *a, double *b, double *c, double *d, int *in, double *y, double *tol, int *info);

static void test_dlagts_basic(void) {
    TEST_SUITE("dlagts_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int job = 0;
    int n = 0;
    double a[1] = {0.0};
    double b[1] = {0.0};
    double c[1] = {0.0};
    double d[1] = {0.0};
    int in = 0;
    double y[1] = {0.0};
    double tol[1] = {0.0};
    int info = 0;
        dlagts_(&job, &n, a, b, c, d, &in, y, tol, &info);
    ASSERT_TRUE(info == 0, "dlagts_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlagts_basic();
    print_test_summary("dlagts_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
