/* Test for zlagts_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlagts_(int *job, int *n, double _Complex *a, double _Complex *b, double _Complex *c, double _Complex *d, int *in, double _Complex *y, double _Complex *tol, int *info);

static void test_zlagts_basic(void) {
    TEST_SUITE("zlagts_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int job = 0;
    int n = 0;
    double _Complex a[1] = {0.0};
    double _Complex b[1] = {0.0};
    double _Complex c[1] = {0.0};
    double _Complex d[1] = {0.0};
    int in = 0;
    double _Complex y[1] = {0.0};
    double _Complex tol[1] = {0.0};
    int info = 0;
        zlagts_(&job, &n, a, b, c, d, &in, y, tol, &info);
    ASSERT_TRUE(info == 0, "zlagts_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlagts_basic();
    print_test_summary("zlagts_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
