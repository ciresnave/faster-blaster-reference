/* Test for zlagtf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlagtf_(int *n, double _Complex *a, double _Complex *lambda, double _Complex *b, double _Complex *c, double _Complex *tol, double _Complex *d, int *in, int *info);

static void test_zlagtf_basic(void) {
    TEST_SUITE("zlagtf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double _Complex a[1] = {0.0};
    double _Complex lambda[1] = {0.0};
    double _Complex b[1] = {0.0};
    double _Complex c[1] = {0.0};
    double _Complex tol[1] = {0.0};
    double _Complex d[1] = {0.0};
    int in = 0;
    int info = 0;
        zlagtf_(&n, a, lambda, b, c, tol, d, &in, &info);
    ASSERT_TRUE(info == 0, "zlagtf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlagtf_basic();
    print_test_summary("zlagtf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
